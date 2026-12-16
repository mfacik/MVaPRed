"""Fail-closed preflight. No writes, downloads, or scheduler submissions."""
# Safety checks for running MVaPRed on the TRUBA (ARF) HPC cluster.
# They check disk quota, the SLURM job allocation and the CPU budget
# before a heavy job starts. "Fail-closed" means: if anything cannot be
# verified, the job stops (raises Hold) instead of continuing.
# On a personal computer host_kind() returns 'unknown', so these checks
# are skipped and only the portable client is used.
import json
import os
import re
import socket
import subprocess
from pathlib import Path

GIB = 1024 ** 3  # bytes in one gibibyte


class Hold(RuntimeError):
    """Raised when a safety check fails; the job must not run."""
    pass

def read_json(path):
    """Read a JSON settings file; any read or parse error becomes a Hold."""
    try:
        return json.loads(path.read_text(encoding='utf-8'))
    except (OSError, ValueError) as exc:
        raise Hold(f'Cannot read {path.name}: {exc}') from exc

def positive_int(value, label):
    """Accept only a real positive integer (not bool, float or text)."""
    if type(value) is not int or value <= 0:
        raise Hold(f'{label}: positive integer required')
    return value

def current_user():
    """Return the current Unix user name (used to match quota and limit files)."""
    import pwd  # Unix-only HPC account lookup; not needed for inference.
    return pwd.getpwuid(os.getuid()).pw_name

def quota_record(root, user):
    """Read the confirmed disk and file-count limits for this user on /arf.

    Returns (disk_limit_kib, inode_limit).
    """
    c = read_json(root / 'configs/verified_quota.json')
    # The record must be confirmed, belong to this user and name its source.
    if not isinstance(c, dict) or c.get('confirmed') is not True or c.get('user') != user or c.get('filesystem') != '/arf' or not c.get('source') or not c.get('confirmed_utc'):
        raise Hold('Quota record is unconfirmed or mismatched')
    return positive_int(c.get('disk_limit_kib'), 'disk_limit_kib'), positive_int(c.get('inode_limit'), 'inode_limit')

def parse_lfs(text):
    """Parse the output of `lfs quota` (Lustre file system) for /arf.

    Returns [used_kib, soft_kib, hard_kib, files, soft_files, hard_files].
    """
    rows = [line.split() for line in text.splitlines() if line.split() and line.split()[0] == '/arf']
    if len(rows) != 1 or len(rows[0]) != 9:
        raise Hold('Unexpected lfs quota format')
    try:
        # Columns 1-3: disk used/soft/hard; columns 5-7: files used/soft/hard.
        vals = [int(rows[0][i]) for i in (1,2,3,5,6,7)]
    except ValueError as exc:
        # lfs marks an exceeded quota with '*', which is not an integer.
        raise Hold('Quota marked exceeded or unparsable') from exc
    if min(vals) < 0:
        raise Hold('Negative quota value')
    return vals

def check_capacity(record, usage, extra_bytes=0, extra_files=0):
    """Check that the planned job stays under 80% of the disk and file quota."""
    if type(extra_bytes) is not int or extra_bytes < 0 or type(extra_files) is not int or extra_files < 0:
        raise Hold('Invalid resource estimate')
    used, soft, hard, files, fsoft, fhard = usage
    # Use the strictest limit: the confirmed record or a non-zero live limit.
    disk = min([record[0]] + [v for v in (soft,hard) if v])
    inode = min([record[1]] + [v for v in (fsoft,fhard) if v])
    # Bytes are rounded up to KiB; 64 MiB and 64 files are kept as a margin.
    if used + (extra_bytes+1023)//1024 + 65536 > disk*4//5 or files + extra_files + 64 > inode*4//5:
        raise Hold('80% personal quota safety ceiling would be exceeded')
    return {'used_kib':used,'files':files,'disk_limit_kib':disk,'inode_limit':inode,'projected_extra_bytes':extra_bytes,'projected_extra_files':extra_files}

def live_quota(root, extra_bytes=0, extra_files=0):
    """Read the live quota with `lfs quota` and check the planned job fits."""
    if not root.resolve().is_relative_to(Path('/arf')):
        raise Hold('Project is not on /arf')
    user = current_user()
    record = quota_record(root,user)
    try:
        p = subprocess.run(['lfs','quota','-u',user,'/arf'],capture_output=True,text=True,check=True,timeout=15,env={**os.environ,'LC_ALL':'C'})
    except (OSError,subprocess.SubprocessError) as exc:
        raise Hold(f'Live quota unavailable: {exc}') from exc
    return check_capacity(record,parse_lfs(p.stdout),extra_bytes,extra_files)

def host_kind(name):
    """Classify the machine by its host name.

    'compute' = a TRUBA compute node, 'login' = a TRUBA login node,
    'unknown' = anything else, for example a personal computer.
    """
    if re.fullmatch(r'(barbun|hamsi|orfoz|akya|orkinos)\d+',name):
        return 'compute'
    if name.startswith('arf-ui'):
        return 'login'
    return 'unknown'

def allocation(cpus, mem_mib, env=None, hostname=None, affinity=None):
    """Check that this process runs inside a SLURM job with enough CPUs and memory.

    env, hostname and affinity can be passed in so the function can be tested.
    """
    env = os.environ if env is None else env
    hostname = socket.gethostname().split('.')[0] if hostname is None else hostname
    # Must be a compute node and inside a SLURM job (numeric job ID).
    if host_kind(hostname) != 'compute' or not re.fullmatch(r'\d+',env.get('SLURM_JOB_ID','')):
        raise Hold('An authorized ARF compute-node SLURM allocation is required')
    try:
        if env.get('SLURM_JOB_NUM_NODES',env.get('SLURM_NNODES','')) != '1':
            raise Hold('Single node allocation required')
        allocated = int(env['SLURM_CPUS_PER_TASK'])
        # SLURM gives memory either per node or per CPU (in MiB).
        node_mem = env.get('SLURM_MEM_PER_NODE')
        per_cpu = env.get('SLURM_MEM_PER_CPU')
        memory = int(node_mem) if node_mem else int(per_cpu)*allocated
        if affinity is None:
            # Number of CPU cores this process is actually allowed to use.
            affinity = len(os.sched_getaffinity(0))
    except (KeyError,TypeError,ValueError,OSError) as exc:
        raise Hold('Cannot verify allocation CPU/memory') from exc
    if cpus > min(allocated,affinity) or mem_mib > memory:
        raise Hold('Allocation smaller than requested stage limits')
    return {'host':hostname,'job_id':env['SLURM_JOB_ID'],'allocated_cpus':allocated,'affinity_cpus':affinity,'allocated_mem_mib':memory}

def bounded_env(cpus):
    """Environment that stops numeric libraries from using more threads than allowed."""
    return {**os.environ,'OMP_NUM_THREADS':str(cpus),'OPENBLAS_NUM_THREADS':str(cpus),'MKL_NUM_THREADS':str(cpus),'NUMEXPR_NUM_THREADS':str(cpus),'PYTHONDONTWRITEBYTECODE':'1','PYTHONNOUSERSITE':'1'}

def verified_compute_policy(root, cpus, minutes):
    """Administrative/user confirmed budget, not a live accounting balance."""
    # Checks the job against the confirmed CPU limit and CPU-minute budget,
    # and against the CPUs this user already has running (squeue).
    c = read_json(root/'configs/verified_hpc_limits.json')
    if not isinstance(c,dict) or c.get('confirmed') is not True or c.get('user') != current_user() or not c.get('source') or not c.get('confirmed_utc'):
        raise Hold('Compute limits unconfirmed')
    limit = positive_int(c.get('max_concurrent_cpus'),'max_concurrent_cpus')
    # Integer CPU-minute budget explicitly authorized for this one job.
    budget = positive_int(c.get('max_job_cpu_minutes'),'max_job_cpu_minutes')
    if cpus > limit or cpus*minutes > budget:
        raise Hold('Job exceeds confirmed compute policy')
    try:
        # Sum the CPUs of this user's running jobs.
        result = subprocess.run(['squeue','-h','-u',current_user(),'-t','RUNNING,COMPLETING,CONFIGURING','-o','%C'],capture_output=True,text=True,check=True,timeout=15)
        running = sum(int(x.strip()) for x in result.stdout.splitlines() if x.strip())
    except (OSError,ValueError,subprocess.SubprocessError) as exc:
        raise Hold(f'Cannot verify concurrent CPUs: {exc}') from exc
    # Running total must include this allocation; reject inconsistent query.
    if running < cpus or running > limit:
        raise Hold('Concurrent CPU query inconsistent or cap exceeded')
    return {'confirmed_cpu_limit':limit,'observed_active_cpus':running,'max_job_cpu_minutes':budget}
