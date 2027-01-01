#!/bin/bash
set -eu
"${py:-python3}" validated.py "$@"
