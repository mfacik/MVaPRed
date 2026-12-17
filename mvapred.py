"""Run the MVaPRed research client from a source checkout."""
import sys
from src.variant_scorer.client import main

if __name__ == '__main__':
    try:
        main()  # the actual program lives in client.py
    except (RuntimeError, ValueError, OSError, KeyError) as e:
        # show expected errors as a single-line message instead of a long traceback
        print('MVaPRed ERROR:', str(e), file=sys.stderr)
        raise SystemExit(1)  # exit code 1 = finished with an error
