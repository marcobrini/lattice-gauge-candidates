# Read the final TeX log first and the BibTeX log second, where applicable.
function count_warning() {
    if (warning ~ /warning: there were undefined (references|citations)/) {
        summaries++
    } else if (warning ~ /[[:space:]]undefined([[:space:].]|$)/) {
        if (warning ~ /warning: (hyper )?reference[[:space:]]/) references++
        if (warning ~ /warning: citation[[:space:]]/) citations++
    }
    warning = ""
}

FILENAME != ARGV[1] {
    if ($0 ~ /^Warning--I didn.t find a database entry for /) missing++
    next
}

/^(LaTeX|Package [^[:space:]]+) Warning:/ {
    count_warning()
    warning = tolower($0)
    next
}

NF == 0 { count_warning() }
warning != "" { warning = warning " " tolower($0) }

END {
    count_warning()
    printf "undefined_references: %d\nundefined_citations: %d\n", references, citations
    printf "undefined_summaries: %d\nbibtex_missing_entries: %d\n", summaries, missing
    exit (references + citations + summaries + missing > 0)
}
