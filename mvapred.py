"""Run the MVaPRed research client from a source checkout."""
import sys
from src.variant_scorer.client import main
if __name__ == '__main__':
    try:
        main()
    except (RuntimeError, ValueError, OSError, KeyError) as e:
        print('MVaPRed ERROR:', str(e), file=sys.stderr)
        raise SystemExit(1)
