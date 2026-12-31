#!/bin/bash
set -eu
exec bash "$(dirname "$0")/../remote.sh" lean "$@"
