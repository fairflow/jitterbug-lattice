#!/bin/sh
# Build stamp under the title of index.html.
#   ./stamp.sh          write it: commit the page first, stamp, then commit the stamp
#   ./stamp.sh --check  fail if the page has changed since it was stamped
# source: git blob hash of the page with the stamp blanked; commit: HEAD when stamped.
set -eu
cd "$(dirname "$0")"
blank() { perl -0777 -pe 's/<!--stamp-->.*?<!--\/stamp-->/<!--stamp--><!--\/stamp-->/s' index.html; }
src=$(blank | git hash-object --stdin | cut -c1-7)

if [ "${1:-}" = "--check" ]; then
  if grep -q "<!--stamp-->explorer · source $src · commit " index.html; then
    echo "stamp is current (source $src)"; exit 0
  fi
  echo "The build stamp is out of date: the page's source is now $src. Run ./stamp.sh and commit." >&2; exit 1
fi

if ! git diff --quiet HEAD -- index.html; then
  # An existing uncommitted stamp is fine; other uncommitted page edits are not.
  head=$(git show HEAD:index.html | perl -0777 -pe 's/<!--stamp-->.*?<!--\/stamp-->/<!--stamp--><!--\/stamp-->/s' | git hash-object --stdin | cut -c1-7)
  [ "$head" = "$src" ] || { echo "Commit index.html first, so that the stamp can name that commit." >&2; exit 1; }
fi
STAMP="explorer · source $src · commit $(git rev-parse --short=7 HEAD) · built $(TZ=Europe/London date '+%Y-%m-%d %H:%M %Z')"
export STAMP
perl -0777 -pi -e 's/<!--stamp-->.*?<!--\/stamp-->/<!--stamp-->$ENV{STAMP}<!--\/stamp-->/s' index.html
echo "$STAMP"
