#!/bin/bash
# usage: build.sh srcdir out [asan]
set -e
Z=$HOME/bwa-ties/zenv
cd "$1"
make clean >/dev/null 2>&1 || true
if [ "$3" = asan ]; then A="asan=1"; else A=""; fi
make -j4 $A INCLUDES=-I$Z/include LIBS="-lm $Z/lib/libz.a -lpthread -lrt" 2>&1 | grep -E "warning|error|Error" || true
cp bwa "$2"
ls -la "$2"
