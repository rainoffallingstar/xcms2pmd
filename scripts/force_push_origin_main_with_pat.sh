#!/usr/bin/env bash
set -euo pipefail

if [[ -z "${GITHUB_PAT:-}" ]]; then
  echo "GITHUB_PAT is not set."
  echo "Set it first, e.g.:"
  echo "  export GITHUB_PAT=***"
  exit 1
fi

tmp_askpass="$(mktemp -t git-askpass.XXXXXX)"
cleanup() { rm -f "$tmp_askpass"; }
trap cleanup EXIT

cat >"$tmp_askpass" <<'EOF'
#!/bin/sh
case "$1" in
  *Username*) echo "x-access-token" ;;
  *Password*) echo "$GITHUB_PAT" ;;
  *) echo "$GITHUB_PAT" ;;
esac
EOF
chmod 700 "$tmp_askpass"

echo "About to force-push rewritten history to origin/main (uses --force-with-lease)."
GIT_TERMINAL_PROMPT=0 GIT_ASKPASS="$tmp_askpass" git push --force-with-lease -u origin main

