"""Independent low-pressure EXAMPLE7 nozzle check with Cantera/VCS."""
import sys
from pathlib import Path
from dos_nozzle_local_cantera import check_nozzle


if __name__ == '__main__':
    check_nozzle(Path(sys.argv[1]).resolve(), '.03', 2233.53)
