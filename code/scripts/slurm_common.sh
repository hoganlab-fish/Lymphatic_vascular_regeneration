#!/usr/bin/env bash
# Shared helpers for the .slurm scripts. Sourced after each script has
# located src/ (that part must stay inline - it is what makes this file
# findable in the first place).

# Check every path exists, and on failure print enough to actually diagnose
# it rather than just asserting it is missing.
#
# "file is definitely there but the script says it isn't" has several
# distinct causes that look identical from a bare error message: wrong cwd,
# a path that resolves somewhere unexpected, a directory that does not exist
# at all, a filename that differs by one character, a dangling symlink, or a
# permission problem on a parent directory. So print the cwd, the absolute
# resolved path, and a listing of the directory actually consulted - the
# listing distinguishes all of them at a glance.
#
#   require_files "hint shown on failure" path1 [path2 ...]
require_files() {
    local hint="$1"; shift
    local missing=0 f
    for f in "$@"; do
        if [ -f "$f" ]; then
            printf '  [ok]      %s\n' "$f"
        else
            missing=1
        fi
    done
    [ "$missing" -eq 0 ] && return 0

    {
        echo ""
        echo "ERROR: required input(s) not found."
        echo "  cwd          : $PWD"
        for f in "$@"; do
            [ -f "$f" ] && continue
            local d b abs
            d=$(dirname "$f"); b=$(basename "$f")
            echo ""
            echo "  looked for   : $f"
            if [ -d "$d" ]; then
                abs="$(cd "$d" && pwd)/$b"
                echo "  resolves to  : $abs"
                if [ -e "$abs" ] || [ -L "$abs" ]; then
                    echo "  NOTE: path exists but is not a regular file (dangling symlink, or a directory):"
                    ls -ld "$abs"  2>&1 | sed 's/^/    /'
                else
                    echo "  directory exists; closest names in it:"
                    ls -la "$d" 2>&1 | grep -iF "$(echo "$b" | cut -c1-24)" | head -10 | sed 's/^/    /' \
                        || echo "    (nothing with a similar name)"
                    echo "  full listing (first 25):"
                    ls -la "$d" 2>&1 | head -25 | sed 's/^/    /'
                fi
            else
                echo "  directory DOES NOT EXIST: $d"
                echo "  nearest existing ancestor:"
                p="$d"
                while [ "$p" != "/" ] && [ "$p" != "." ] && [ ! -d "$p" ]; do p=$(dirname "$p"); done
                echo "    $p" ; ls -la "$p" 2>&1 | head -15 | sed 's/^/    /'
            fi
        done
        [ -n "$hint" ] && { echo ""; echo "  hint         : $hint"; }
    } >&2
    return 1
}
