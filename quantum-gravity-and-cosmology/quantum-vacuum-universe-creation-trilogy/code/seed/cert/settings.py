"""Parameters of the archived paired builds."""
from hashlib import sha256
import json
from pathlib import Path
import shlex
import subprocess
import sys

HERE = Path(__file__).resolve().parent
HOSTS = ("x86a", "x86b")
MODES = {
    "release": ["-O3", "-DNDEBUG"],
    "sanitized": ["-O1", "-g", "-fsanitize=address,undefined",
                  "-fno-sanitize-recover=all", "-ftrapv", "-fno-omit-frame-pointer",
                  "-fno-pie", "-no-pie"],
}
PREFIX = ["g++", "-std=c++20", "-Wall", "-Wextra", "-Werror"]
SUFFIX = ["engine.cpp", "-lflint", "-lgmp", "-lmpfr", "-o", "engine"]
ENV = dict(ASAN_OPTIONS="halt_on_error=1:detect_leaks=1",
           UBSAN_OPTIONS="halt_on_error=1:print_stacktrace=1", OMP_NUM_THREADS="1")
MUTATIONS = dict(lag="delay", tail="tail exponent", phase="optical connection",
                 width="Volterra contraction", budget="H6 budget", large="transport improvement", radius="radius three",
                 slope="wall gap", cutoff="cutoff drop", light="light gain",
                 edge="front derivative", bracket="extreme bracket")
BITS = ["256", "512"]

def digest(raw):
    return sha256(raw).hexdigest()


def commands():
    return {mode: PREFIX + flags + SUFFIX for mode, flags in MODES.items()}


