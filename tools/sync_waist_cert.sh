#!/bin/sh
set -eu

repo=$(cd "$(dirname "$0")/.." && pwd)
src=${WAIST_CERT_SRC:-$repo/../waist-cert}
dst=$repo/waist-cert
dry=0
force=0

for arg in "$@"; do
    case $arg in
        --dry-run|-n) dry=1 ;;
        --force) force=1 ;;
        *) echo "usage: $0 [--dry-run] [--force]" >&2; exit 2 ;;
    esac
done

[ -d "$src" ] || { echo "source $src not found" >&2; exit 2; }
src=$(cd "$src" && pwd)

excluded() {
    case $1 in
        interim/logs/shard[1-9].txt) return 1 ;;
        RELEASE-NOTES.md|PACKAGE-REPORT.md|STAGE-F-REPORT.md|STAGE-G-REPORT.md) return 0 ;;
        run_smoke/*|interim/*|logs/band/*|rebuild/*|rerun/*) return 0 ;;
        arb/arb_run_start.txt) return 0 ;;
        logs/mutations/family/summary_light.txt|logs/mutations/family/summary_heavy.txt) return 0 ;;
        logs/archival_family_full_console.txt|logs/family_check_output.txt) return 0 ;;
        logs/fullpar/*|logs/family_fullpar_output.txt) return 0 ;;
        tools/run_family_stitch.sh|tools/run_family_full.sh|tools/make_interim_manifest.py) return 0 ;;
        *__pycache__/*|*.pyc) return 0 ;;
    esac
    return 1
}

verdict=$src/logs/family_stitch_output.txt
last=$( [ -f "$verdict" ] && tail -n 1 "$verdict" || true )
case $last in
    "STITCH F PASS"*) run_state="verified: $(printf '%s' "$last" | cut -c1-60)" ;;
    *) run_state="NOT verified (last line of logs/family_stitch_output.txt is not STITCH F PASS)" ;;
esac

list=$(mktemp)
skip=$(mktemp)
trap 'rm -f "$list" "$skip"' EXIT
(cd "$src" && find . -type f | sed 's|^\./||' | LC_ALL=C sort) | while IFS= read -r f; do
    if excluded "$f"; then
        printf '%s\n' "$f" >> "$skip"
    else
        printf '%s\n' "$f" >> "$list"
    fi
done

count=$(wc -l < "$list" | tr -d ' ')
bytes=$(cd "$src" && tr '\n' '\0' < "$list" | xargs -0 cat | wc -c | tr -d ' ')
nskip=$(wc -l < "$skip" | tr -d ' ')

echo "source      $src"
echo "destination $dst"
echo "stage F     $run_state"
if grep -q '%FULLPAR-RESULT' "$src/README.md"; then
    echo "README.md   still contains %FULLPAR-RESULT markers"
fi

if [ "$dry" -eq 1 ]; then
    echo "dry run: would copy $count files ($bytes bytes), excluding $nskip files"
    sed 's/^/  copy /' "$list"
    echo "excluded:"
    sed 's/^/  skip /' "$skip"
else
    case $run_state in
        verified*) ;;
        *) [ "$force" -eq 1 ] || { echo "refusing to copy without a STITCH F PASS verdict in logs/family_stitch_output.txt (use --force)" >&2; exit 3; } ;;
    esac
    while IFS= read -r f; do
        mkdir -p "$dst/$(dirname "$f")"
        cp -p "$src/$f" "$dst/$f"
    done < "$list"
    echo "copied $count files ($bytes bytes), excluded $nskip files"
fi

if [ -d "$dst" ]; then
    stale=$(cd "$dst" && find . -type f | sed 's|^\./||' | LC_ALL=C sort | while IFS= read -r f; do
        grep -qxF "$f" "$list" || printf '%s\n' "$f"
    done)
    if [ -n "$stale" ]; then
        echo "in the destination but not in the copy list (not deleted):"
        printf '%s\n' "$stale" | sed 's/^/  stale /'
    fi
fi
