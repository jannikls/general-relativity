#!/bin/bash
set -eu
# Run in a prepared Mathlib environment, with LEAN_PATH already exported.
lean --version | grep -F 'version 4.37.1,'
exec lean -j 3 --stdin
