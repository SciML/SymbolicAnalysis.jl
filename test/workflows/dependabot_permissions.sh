#!/bin/sh
# The reusable workflow requires these permissions from its caller.
set -eu
workflow=${1:-.github/workflows/DependabotAutoMerge.yml}
grep -Fq 'SciML/.github/.github/workflows/dependabot-automerge.yml@v1' "$workflow"
permissions=$(awk '/^permissions:$/ { in_permissions=1; next } in_permissions && /^[^ ]/ { exit } in_permissions { print }' "$workflow")
failed=0
for permission in 'contents: write' 'pull-requests: write' 'checks: read' 'statuses: read'; do
    if ! printf '%s\n' "$permissions" | grep -Fxq "  $permission"; then
        printf 'FAIL: missing %s\n' "$permission"
        failed=1
    fi
done
if [ "$failed" -ne 0 ]; then exit 1; fi
printf 'PASS: reusable workflow permissions\n'
