#!/bin/zsh
set -eu
cd -- "${0:A:h}"
exec "${REACTION_ENGINEERING_PYTHON:-python3}" -B "$PWD/助手.py" "$@"
