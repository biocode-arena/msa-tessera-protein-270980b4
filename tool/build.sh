#!/bin/sh
set -eu
cd "$(dirname "$0")"
g++ -std=c++17 -O3 -march=native -ffast-math -fopenmp -DNDEBUG -Wall -Wextra main.cpp -o tessera
