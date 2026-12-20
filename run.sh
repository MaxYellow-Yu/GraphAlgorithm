#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build
compiler="${CXX:-g++}"
flags=(-std=c++17 -Wall -Wextra -Wpedantic -Iinclude)
suffix=""
case "$(uname -s)" in MINGW*|MSYS*|CYGWIN*) suffix=".exe";; esac
cli="./build/graph_cli$suffix"
tests="./build/tests$suffix"
"$compiler" "${flags[@]}" examples/graph_cli.cpp -o "$cli"
if [[ ${1:-test} == test ]]; then
    "$compiler" "${flags[@]}" tests/test.cpp -o "$tests"
    "$tests"
    check_case() {
        local output
        output=$("$cli" "$1" < "cases/$2.txt")
        if ! grep -Fxq "$3" <<< "${output//$'\r'/}"; then
            echo "Failed $1: $output" >&2
            exit 1
        fi
        echo "PASS $1 $3"
    }
    check_case prim undirected 'cost 7'
    check_case hk bipartite 'size 3'
    check_case postman postman 'cost 18'
    check_case dinic flow 'value 5'
    check_case bellman-ford negative 'dist 0 2 -2 1 INF'
    check_case dmp k33 'NO'
elif [[ $1 != build ]]; then
    "$cli" "$1" < "${2:?provide an input file}"
fi
