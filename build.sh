#!/bin/sh

if [ -z "$1" ]; then
    echo "Usage: $0 <directory>"
    exit 1
fi

dir="${1%/}"

mkdir -p "$dir/build" && pdflatex -interaction=batchmode -output-directory="$dir/build" "$dir"/*.tex

for pdf in "$dir/build"/*.pdf; do
    [ -e "$pdf" ] && mv "$pdf" "$dir/"
done