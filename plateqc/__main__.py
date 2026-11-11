"""`python -m plateqc`: command-line entry point (see `plateqc.cli`)."""
import sys

from .cli import main

sys.exit(main())
