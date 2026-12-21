#!/bin/sh
set -eu
cd "$(dirname "$0")"
CXX="${CXX:-g++}"
"$CXX" -O2 -std=c++17 -pthread -o miraalign src/main.cpp
