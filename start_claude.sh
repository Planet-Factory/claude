#!/bin/bash
# Start CLAuDE: double-click this file (Linux: or run ./start_claude.sh in a terminal).
# It checks that Python 3.11+ and the packages CLAuDE needs are installed,
# offers to install anything missing, offers to remove older copies of
# CLAuDE from the folder this one is in (asking about each), then opens CLAuDE (see model/start_claude.py).
cd "$(dirname "$0")/model" || exit 1
if command -v python3 >/dev/null 2>&1; then
    python3 start_claude.py "$@"
else
    echo "CLAuDE needs Python 3.11 or later, which was not found on this computer."
    echo "Download it from https://www.python.org/downloads/, then double-click this file again."
    read -r -p "Press Enter to close."
fi
