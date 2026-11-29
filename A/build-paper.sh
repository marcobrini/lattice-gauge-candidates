#!/bin/sh
set -eu

export LC_ALL=C
export SOURCE_DATE_EPOCH=${SOURCE_DATE_EPOCH:-1795392000}
package_dir=$(CDPATH= cd -P "$(dirname "$0")" && pwd -P)
tectonic=${TECTONIC:-tectonic}
engine=${PAPER_TEX_ENGINE:-auto}
if [ "$engine" = auto ]; then
    if command -v "$tectonic" >/dev/null 2>&1; then
        engine=tectonic
    else
        engine=pdflatex
    fi
fi

case "$engine" in
    tectonic) executable=$tectonic ;;
    pdflatex) executable=pdflatex ;;
    *) printf 'Set PAPER_TEX_ENGINE to auto, tectonic or pdflatex.\n' >&2; exit 2 ;;
esac

if ! executable_path=$(command -v "$executable") || [ ! -f "$executable_path" ] || [ ! -x "$executable_path" ]; then
    printf 'Required TeX engine unavailable: %s\n' "$executable" >&2
    exit 1
fi
case "$executable_path" in
    /*) ;;
    *) executable_path=$PWD/$executable_path ;;
esac

for command in awk pdfinfo sha256sum; do
    if ! command -v "$command" >/dev/null 2>&1; then
        printf 'Required command unavailable: %s\n' "$command" >&2
        exit 1
    fi
done

mkdir -p "$package_dir/build-run"
run_dir=$(mktemp -d "$package_dir/build-run/run.XXXXXX")
cp "$package_dir/paper.tex" "$run_dir/"
if [ -f "$package_dir/references.bib" ]; then
    cp "$package_dir/references.bib" "$package_dir/paper.bbl" "$run_dir/"
fi

printf 'Build directory: %s\n' "$run_dir"
cd "$run_dir"
engine_version=$("$executable_path" --version)
case "$engine" in
    tectonic)
        if ! "$executable_path" -X compile --keep-logs paper.tex > tectonic.log 2>&1; then
            printf 'Tectonic failed. See %s/tectonic.log\n' "$run_dir" >&2
            exit 1
        fi
        ;;
    pdflatex)
        export FORCE_SOURCE_DATE=1
        for pass in 1 2 3; do
            if ! "$executable_path" -interaction=nonstopmode -halt-on-error -file-line-error \
                -no-shell-escape paper.tex > "pdflatex-$pass.log" 2>&1; then
                printf 'pdfLaTeX pass %s failed. See %s/pdflatex-%s.log\n' "$pass" "$run_dir" "$pass" >&2
                exit 1
            fi
        done
        ;;
esac

if [ ! -s paper.log ]; then
    printf 'Missing final TeX log in %s\n' "$run_dir" >&2
    exit 1
fi
set -- paper.log
if [ "$engine" = tectonic ] && [ -f references.bib ]; then
    if [ ! -s paper.blg ]; then
        printf 'Missing final BibTeX log in %s\n' "$run_dir" >&2
        exit 1
    fi
    set -- "$@" paper.blg
fi

printf 'engine: %s\nsource_date_epoch: %s\n' "${engine_version%%'
'*}" "$SOURCE_DATE_EPOCH" > report.txt
if ! awk -f "$package_dir/check-references.awk" "$@" >> report.txt; then
    printf 'Undefined references or citations. See %s/report.txt\n' "$run_dir" >&2
    exit 1
fi
if ! awk '
    /^!/ { errors++ }
    /^Overfull/ { overfull++ }
    /^Underfull.*badness 10000/ { bad_boxes++ }
    END {
        printf "tex_errors: %d\noverfull_boxes: %d\nunderfull_boxes_badness_10000: %d\n", errors, overfull, bad_boxes
        exit (errors + overfull + bad_boxes > 0)
    }
' paper.log >> report.txt; then
    printf 'Final TeX log failed the error or box checks. See %s/report.txt\n' "$run_dir" >&2
    exit 1
fi
pdf_info=$(pdfinfo paper.pdf)
pages=$(printf '%s\n' "$pdf_info" | awk '
    $1 == "Pages:" { count++; if (NF == 2 && $2 ~ /^[1-9][0-9]*$/) pages = $2 }
    END { if (count != 1 || pages == "") exit 1; print pages }
')
printf 'pages: %s\n' "$pages" >> report.txt
sha256sum paper.tex paper.pdf >> report.txt
printf '%s: %s pages, 0 undefined references or citations.\n' "$run_dir/paper.pdf" "$pages"
