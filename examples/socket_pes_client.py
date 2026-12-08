#!/usr/bin/env python3
"""Run the installed CHEMPESLIB socket client from a source checkout.

Start the matching provider in another terminal, for example:

    chempeslib-provider socket YRH YRH_LEPS_ModelSurface \
        --host 127.0.0.1 --port 8021

Then run this program with ``examples/YRH.xyz``.  The two processes exchange
coordinates, energies, gradients, and available couplings through a persistent
TCP socket.  The client obtains a numerical Hessian through central differences
of gradient requests made over that same connection.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from chempeslib.core.python.socket_client_cli import main


if __name__ == "__main__":
    raise SystemExit(main())
