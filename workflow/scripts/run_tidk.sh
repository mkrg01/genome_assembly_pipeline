#!/usr/bin/env bash
set -euo pipefail

command=$1
database=$2
shift 2
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
export HOME="$scratch"
export XDG_DATA_HOME="$HOME/.local/share"
mkdir -p "$XDG_DATA_HOME/tidk"
cache="$XDG_DATA_HOME/tidk/tidk_database.csv"
if [[ $command == build ]]; then
    tidk build
    test -s "$cache"
    cp "$cache" "$database"
else
    cp "$database" "$cache"
    tidk "$command" "$@"
fi
