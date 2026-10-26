#!/bin/zsh
# Kept for backwards compatibility: the build is reproduce.sh (both PDFs) or make.
exec "$(dirname "$0")/reproduce.sh" "$@"
