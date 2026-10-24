#!/usr/bin/env bash

# Activate the CAD regulatory prioritization project environment.

PROJECT_DIR="$HOME/cad-regulatory-prioritization"

if [[ ! -d "$PROJECT_DIR" ]]; then
    echo "Error: Project directory not found: $PROJECT_DIR"
    return 1 2>/dev/null || exit 1
fi

cd "$PROJECT_DIR" || return 1 2>/dev/null || exit 1

if [[ ! -f ".venv/bin/activate" ]]; then
    echo "Error: Python virtual environment not found."
    return 1 2>/dev/null || exit 1
fi

source .venv/bin/activate

echo "CAD project environment activated."
echo "Project directory: $PWD"
echo "Python: $(which python)"
