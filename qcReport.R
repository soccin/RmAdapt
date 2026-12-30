#!/usr/bin/env Rscript
#
# qcReport.R
#
# Make the QC report on all rmAdapt.sh runs below the current directory.
# Called by qcReport.sh; use that script, because it checks the arguments and
# keeps the temporary files of R off /tmp.
#
# Usage: Rscript qcReport.R STATUS PREFIX
#   STATUS  output of checkSlurmRuns.sh
#   PREFIX  the report is PREFIX.html and PREFIX.xlsx; existing ones are replaced
#

suppressPackageStartupMessages({
  library(tidyverse)
  library(fs)
  library(glue)
  library(ggiraph)
  library(patchwork)
  library(htmltools)
})

WARN_PCT <- 20      # percent discarded; same level as WARN_PCT in rmAdapt.sh
LANE_POINTS <- 2    # largest expected difference between a lane and its sample
KIT_SHARE <- 0.95   # share of the adapter found that must come from the kit used
MAX_TABLE <- 6      # larger tables go in the Excel file, never in the HTML

COL_KEPT <- "#257de0"
COL_DISCARDED <- "#f47230"
COL_TEXT <- "#191919"
COL_TEXT2 <- "#666666"
COL_GRID <- "#e7e7e7"

die <- function(text) {
  message(glue("ERROR: {text}"))
  quit(save = "no", status = 1)
}

# ---------------------------------------------------------------------------
# Number formats
# ---------------------------------------------------------------------------

fmt_int <- scales::label_comma(accuracy = 1)

fmt_count <- function(x) {
  case_when(
    x >= 1e9 ~ str_c(scales::comma(x / 1e9, accuracy = 0.1), " billion"),
    x >= 1e6 ~ str_c(scales::comma(x / 1e6, accuracy = 0.1), " million"),
    .default = fmt_int(x)
  )
}

fmt_gb <- function(x) {
  if_else(x < 100, scales::comma(x, accuracy = 0.1), fmt_int(x))
}

# Two decimals below 1 percent, so that 0.1 and 0.13 can be told apart.
fmt_pct <- function(x) {
  if_else(x > 0 & x < 1, sprintf("%.2f%%", x), sprintf("%.1f%%", x))
}

# "1 run", "2 runs"
plural <- function(n, noun) {
  str_c(fmt_int(n), " ", noun, if_else(n == 1, "", "s"))
}

# Distinct values with their number of runs, if there is more than one value.
list_values <- function(x) {
  counts <- tibble(value = replace_na(as.character(x), "unknown")) |>
    count(value, sort = TRUE)
  if (nrow(counts) == 1) {
    return(counts$value)
  }
  shown <- counts |> slice_head(n = 3)
  rest <- nrow(counts) - nrow(shown)
  str_c(
    str_c(glue("{shown$value} ({map_chr(shown$n, plural, 'run')})"), collapse = ", "),
    if (rest > 0) glue(" and {rest} more") else ""
  )
}

# ---------------------------------------------------------------------------
# Read the output of rmAdapt.sh and checkSlurmRuns.sh
# ---------------------------------------------------------------------------

read_status <- function(file) {
  lines <- read_lines(file)
  total <- str_match(last(lines), "^(ALL|NOT) DONE: (\\d+) of (\\d+)")
  if (is.na(total[1])) {
    die(glue("cannot read the output of checkSlurmRuns.sh: {last(lines)}"))
  }
  not_done <- str_match(
    lines,
    "^(FAILED|UNFINISHED|MISSING)\\s+(.*?)(?:  \\(log: (.*)\\))?$"
  )
  list(
    n_done = as.integer(total[3]),
    n_all = as.integer(total[4]),
    not_done = tibble(
      status = not_done[, 2], r1 = not_done[, 3], log = not_done[, 4]
    ) |>
      filter(!is.na(status))
  )
}

read_text <- function(file) {
  if (file_exists(file)) read_file(file) else ""
}

# Share of the adapter found by chelae that comes from the kit used.
# The text looks like "truseq 14,454, nextera 1".
kit_share <- function(text, kit) {
  hits <- str_match_all(text, "([a-z][a-z-]*) ([0-9][0-9,]*)")[[1]]
  counts <- parse_number(hits[, 3])
  sum(counts[hits[, 2] == kit]) / sum(counts)
}

# One row for each finished run, from its summary, metrics, log and DONE file.
read_runs <- function(dir) {
  files <- dir_ls(
    dir, recurse = TRUE, type = "file", glob = "*.rmAdapt.summary.tsv", fail = FALSE
  )
  if (length(files) == 0) {
    die(glue("no finished rmAdapt.sh run found in {dir}, so there is nothing to report."))
  }
  summaries <- read_tsv(
    files,
    id = "file",
    col_types = cols(
      .default = "c", read_length = "d", pairs_in = "d", pairs_kept = "d",
      pairs_discarded = "d", pct_discarded = "d"
    )
  ) |>
    mutate(
      base = str_remove(file, "\\.summary\\.tsv$"),
      log_text = map_chr(str_c(base, ".log"), read_text),
      done_text = map_chr(str_c(base, ".DONE"), read_text)
    ) |>
    # The rule of checkSlurmRuns.sh: a DONE file, or for v1.0.0 a log that ends
    # with the output directory.
    filter(done_text != "" | str_detect(log_text, "\nOutput directory: [^\n]*\n*$"))
  if (nrow(summaries) == 0) {
    die(glue("no rmAdapt.sh run in {dir} is finished, so there is nothing to report."))
  }

  metric_files <- str_c(summaries$base, ".metrics.tsv")
  lost <- metric_files[!file_exists(metric_files)]
  if (length(lost) > 0) {
    die(glue("{length(lost)} metrics files are missing, the first is {lost[1]}."))
  }
  metrics <- read_tsv(metric_files, id = "file", col_types = cols(.default = "d")) |>
    mutate(base = str_remove(file, "\\.metrics\\.tsv$")) |>
    select(-file)

  runs <- summaries |>
    left_join(metrics, by = "base") |>
    mutate(
      # A rerun appends to the log, so use the part of the last run.
      log_text = str_split(log_text, "(?m)^=== rmAdapt\\.sh ") |> map_chr(last),
      sample = coalesce(
        str_extract(r1, "/Sample_([^/]+)/[^/]+$", group = 1),
        str_remove(stem, "(_S\\d+)?(_L\\d{3})?(_\\d{3})?$")
      ),
      project = str_extract(r1, "/Project_([^/]+)/", group = 1),
      flowcell = str_extract(r1, ".*/FASTQ/([^/]+)/(?:[^/]+/)+[^/]+$", group = 1) |>
        replace_na("unknown"),
      lane = str_extract(path_file(r1), "_(L\\d{3})_", group = 1),
      rmadapt_version = str_extract(log_text, "^v(\\S+)", group = 1),
      started = str_extract(log_text, "^v\\S+ (\\S+ \\S+) on ", group = 1),
      finished = str_extract(done_text, "(?m)^Date: (.*)$", group = 1),
      minutes = as.numeric(ymd_hms(finished) - ymd_hms(started), units = "mins"),
      node = str_extract(log_text, "^v[^\n]* on (\\S+), job", group = 1),
      job = str_extract(log_text, "^v[^\n]*, job (\\S+)", group = 1),
      kit = str_extract(adapter_option, "^--kit (\\S+)$", group = 1) |>
        replace_na("detected sequences"),
      adapter_found = str_extract(
        log_text, "read-throughs among the first [0-9,]+ pairs: ([^;]+);", group = 1
      ),
      kit_share = map2_dbl(adapter_found, kit, kit_share),
      too_little = str_detect(log_text, "Too few adapter read-throughs"),
      kit_check = case_when(
        kit == "detected sequences" ~ "no kit used",
        kit_share >= KIT_SHARE ~ "match",
        kit_share < KIT_SHARE ~ "other kit found",
        too_little ~ "too little adapter",
        .default = "not in log"
      ),
      output_dir = path_dir(file),
      log = str_c(base, ".log")
    )

  wrong <- runs |> filter(pairs_in != reads_in | pairs_kept != reads_out)
  if (nrow(wrong) > 0) {
    die(glue("the summary and metrics files of {wrong$base[1]} do not agree."))
  }
  twice <- runs |> filter(n() > 1, .by = r1) |> arrange(r1)
  if (nrow(twice) > 0) {
    die(glue(
      "{twice$r1[1]} was processed more than once, in {twice$output_dir[1]} and ",
      "{twice$output_dir[2]}, so its pairs would be counted twice. ",
      "Move one of the output directories out of {dir}."
    ))
  }
  runs
}

# Pool the runs of each group.
pool_runs <- function(runs, ...) {
  runs |>
    summarize(
      runs = n(),
      flowcells = n_distinct(flowcell),
      pct_lane_min = min(pct_discarded),
      pct_lane_max = max(pct_discarded),
      across(c(pairs_in, pairs_kept, pairs_discarded), sum),
      gb_in = sum(bases_in) / 1e9,
      gb_kept = sum(bases_out) / 1e9,
      q30_in = 100 * sum(q30_before_r1 + q30_before_r2) / sum(bases_in),
      q30_kept = 100 * sum(q30_after_r1 + q30_after_r2) / sum(bases_out),
      .by = c(...)
    ) |>
    mutate(pct_discarded = 100 * pairs_discarded / pairs_in)
}

# ---------------------------------------------------------------------------
# Checks
# ---------------------------------------------------------------------------

check_done <- function(status) {
  if (nrow(status$not_done) == 0) {
    return(list(ok = TRUE, text = glue(
      "{status$n_done} of {plural(status$n_all, 'run')} finished."
    )))
  }
  counts <- status$not_done |> count(status)
  list(ok = FALSE, text = glue(
    "{status$n_done} of {plural(status$n_all, 'run')} finished. Not counted here: ",
    "{str_c(counts$n, ' ', str_to_lower(counts$status), collapse = ', ')}. ",
    "The Excel sheet Not_done names them."
  ))
}

check_discarded <- function(samples, runs) {
  top <- samples |> slice_max(pct_discarded, n = 1, with_ties = FALSE)
  high <- samples |> filter(pct_discarded > WARN_PCT)
  highest <- glue("Highest: {top$label}, {fmt_pct(top$pct_discarded)}.")
  if (nrow(high) == 0) {
    return(list(ok = TRUE, text = glue(
      "No sample lost more than {WARN_PCT}% of its pairs. {highest}"
    )))
  }
  kits <- runs |> filter(sample %in% high$sample) |> pull(kit_check)
  reason <- if (all(kits == "match")) {
    str_c(
      " The adapter found matches the kit used, so these libraries have many",
      " inserts shorter than the reads."
    )
  } else {
    " Check that the kit is right for these samples."
  }
  list(ok = FALSE, text = glue(
    "{nrow(high)} of {plural(nrow(samples), 'sample')} lost more than ",
    "{WARN_PCT}% of their pairs. {highest}{reason}"
  ))
}

check_kit <- function(runs) {
  n <- function(value) sum(runs$kit_check == value)
  few <- runs |> filter(kit_check == "too little adapter")
  text <- c(
    glue("The adapter found matches the kit used in {n('match')} of {plural(nrow(runs), 'run')}."),
    if (nrow(few) > 0) glue(
      "{plural(nrow(few), 'run')} had too little adapter to tell and lost at most ",
      "{fmt_pct(max(few$pct_discarded))} of pairs."
    ),
    if (n("other kit found") > 0) glue(
      "{plural(n('other kit found'), 'run')} had adapter from another kit."
    ),
    if (n("no kit used") > 0) glue(
      "{plural(n('no kit used'), 'run')} used the detected sequences, which miss ",
      "more pairs than a kit."
    ),
    if (n("not in log") > 0) glue(
      "{plural(n('not in log'), 'run')} had no kit information in the log."
    )
  )
  ok <- all(runs$kit_check %in% c("match", "too little adapter"))
  if (!ok) {
    text <- c(text, "See kit_check in the Excel sheet Lanes.")
  }
  list(ok = ok, text = str_c(text, collapse = " "))
}

check_lanes <- function(runs) {
  far <- sum(abs(runs$diff_from_sample) > LANE_POINTS)
  if (far > 0) {
    return(list(ok = FALSE, text = glue(
      "Lanes more than {LANE_POINTS} percentage points from their sample: {far}. ",
      "See diff_from_sample in the Excel sheet Lanes."
    )))
  }
  largest <- sprintf("%.1f", max(abs(runs$diff_from_sample)))
  list(ok = TRUE, text = glue(
    "Every lane is within {LANE_POINTS} percentage points of its sample. ",
    "Largest difference: {largest}."
  ))
}

check_settings <- function(runs) {
  settings <- c(
    "kit" = "kit", "read length" = "read_length",
    "rmAdapt.sh version" = "rmadapt_version", "chelae version" = "chelae_version"
  )
  mixed <- settings[map_lgl(settings, \(name) n_distinct(runs[[name]]) > 1)]
  if (length(mixed) == 0) {
    return(list(ok = TRUE, text = "All runs used the same kit, read length and versions."))
  }
  list(ok = FALSE, text = glue(
    "Runs differ in {str_c(names(mixed), collapse = ', ')}. See Run details below."
  ))
}

# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

make_plot <- function(samples, runs) {
  n <- nrow(samples)
  samples <- samples |> mutate(label = fct_reorder(label, pct_discarded))
  lanes <- runs |>
    mutate(
      label = factor(label, levels = levels(samples$label)),
      tip = glue(
        "{label}, {coalesce(lane, stem)}, {flowcell}: {fmt_pct(pct_discarded)} of ",
        "{fmt_count(pairs_in)} pairs discarded"
      )
    )
  bars <- samples |>
    pivot_longer(
      c(pairs_kept, pairs_discarded), names_to = "type", values_to = "pairs"
    ) |>
    mutate(
      type = fct_recode(type, Kept = "pairs_kept", Discarded = "pairs_discarded") |>
        fct_relevel("Discarded", "Kept"),
      tip = glue("{label}: {fmt_count(pairs)} pairs {str_to_lower(type)}")
    )
  unit <- if (max(samples$pairs_in) >= 1e7) 1e6 else 1
  unit_name <- if (unit == 1e6) " (millions)" else ""
  right <- max(lanes$pct_discarded)
  if (right == 0) {
    right <- 1
  }

  look <- theme_minimal(base_size = 10) +
    theme(
      text = element_text(color = COL_TEXT),
      axis.text = element_text(color = COL_TEXT2),
      axis.text.y = element_text(color = COL_TEXT),
      axis.title = element_blank(),
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      panel.grid.major.x = element_line(color = COL_GRID, linewidth = 0.3),
      plot.title = element_text(face = "bold", size = 11),
      plot.subtitle = element_text(color = COL_TEXT2, size = 9),
      legend.position = "none"
    )
  # Room above the first row for the name of the dashed line.
  rows <- scale_y_discrete(expand = expansion(add = c(0.6, 1.3)))

  # Far below the warning level the line would only squeeze the bars.
  warning_line <- if (right > WARN_PCT * 0.85) {
    list(
      annotate(
        "segment", x = WARN_PCT, xend = WARN_PCT, y = 0.4, yend = n + 0.7,
        linetype = "42", linewidth = 0.5, color = COL_TEXT2
      ),
      annotate(
        "text", x = WARN_PCT, y = n + 1.1, size = 2.9, color = COL_TEXT2,
        label = glue("{WARN_PCT}% warning level")
      )
    )
  }

  left_plot <- ggplot(samples, aes(y = label)) +
    geom_col_interactive(
      aes(
        x = pct_discarded,
        tooltip = glue("{label}: {fmt_pct(pct_discarded)} of all pairs discarded")
      ),
      width = 0.6, fill = COL_DISCARDED
    ) +
    warning_line +
    geom_point_interactive(
      data = lanes, aes(x = pct_discarded, tooltip = tip),
      shape = 21, size = 1.9, stroke = 0.4, fill = COL_TEXT, color = "white"
    ) +
    geom_text(
      aes(label = fmt_pct(pct_discarded)),
      x = right * 1.2, hjust = 1, size = 3, color = COL_TEXT
    ) +
    rows +
    scale_x_continuous(
      limits = c(0, right * 1.2), expand = expansion(mult = c(0, 0.01)),
      breaks = \(range) scales::breaks_extended(5)(c(0, right)) |> keep(\(x) x <= right),
      labels = scales::label_number(suffix = "%")
    ) +
    coord_cartesian(clip = "off") +
    labs(
      title = "Pairs discarded",
      subtitle = "Bar and number: whole sample. Dots: single lanes."
    ) +
    look

  # Without group, the tooltips would set the order of the stacked parts.
  right_plot <- ggplot(bars, aes(x = pairs / unit, y = label, fill = type, group = type)) +
    geom_col_interactive(
      aes(tooltip = tip), width = 0.6, color = "white", linewidth = 0.4
    ) +
    rows +
    scale_x_continuous(
      labels = scales::label_comma(), expand = expansion(mult = c(0, 0.04))
    ) +
    scale_fill_manual(
      values = c(Kept = COL_KEPT, Discarded = COL_DISCARDED),
      breaks = c("Kept", "Discarded")
    ) +
    labs(title = glue("Read pairs{unit_name}"), fill = NULL) +
    look +
    theme(
      axis.text.y = element_blank(),
      legend.position = "top", legend.justification = "left",
      legend.key.size = unit(9, "pt"), legend.margin = margin(0, 0, 0, 0)
    )

  file <- file_temp(ext = "svg")
  dsvg(file, width = 10, height = 1.1 + 0.24 * (n + 1), standalone = FALSE, setdims = FALSE)
  print(left_plot + right_plot + plot_layout(widths = c(1.15, 1)))
  invisible(dev.off())
  svg <- read_file(file)
  file_delete(file)
  svg
}

# ---------------------------------------------------------------------------
# HTML
# ---------------------------------------------------------------------------

CSS <- r"---(
:root { color-scheme: light; }
body { margin: 0; background: #f9f9f9; color: #191919;
  font: 15px/1.5 system-ui, -apple-system, "Segoe UI", Arial, sans-serif; }
main { max-width: 1040px; margin: 0 auto; padding: 32px 24px 48px; }
h1 { font-size: 26px; line-height: 1.25; margin: 0; }
h2 { font-size: 17px; margin: 0 0 12px; }
.sub { color: #666666; margin: 4px 0 24px; overflow-wrap: anywhere; }
section { background: #ffffff; border: 1px solid #e7e7e7; border-radius: 8px;
  padding: 20px 24px; margin-bottom: 20px; }
.tiles { display: grid; grid-template-columns: repeat(auto-fit, minmax(190px, 1fr));
  gap: 16px; margin-bottom: 20px; }
.tile { background: #ffffff; border: 1px solid #e7e7e7; border-radius: 8px;
  padding: 14px 18px; }
.tile .name { color: #666666; font-size: 13px; }
.tile .value { font-size: 28px; font-weight: 600; line-height: 1.3; }
.tile .note { color: #666666; font-size: 13px; }
table { border-collapse: collapse; width: 100%; }
th, td { text-align: left; vertical-align: top; padding: 8px 16px 8px 0;
  border-bottom: 1px solid #e7e7e7; overflow-wrap: anywhere; }
tr:last-child td { border-bottom: none; }
th { color: #666666; font-weight: 600; font-size: 13px; }
td:first-child { white-space: nowrap; font-weight: 600; }
.numbers { width: auto; }
.numbers th:not(:first-child), .numbers td:not(:first-child) {
  text-align: right; padding-left: 32px; font-variant-numeric: tabular-nums; }
.mark { display: inline-block; min-width: 58px; text-align: center; font-size: 12px;
  font-weight: 700; border-radius: 4px; padding: 1px 6px; }
.mark.ok { background: #e2f5e4; color: #006c10; }
.mark.check { background: #fbb315; color: #0b0b0b; }
svg { display: block; width: 100%; height: auto; }
svg text { font-family: "Liberation Sans", Arial, Helvetica, sans-serif; }
svg [title]:hover { opacity: 0.75; }
p { margin: 0 0 10px; }
p:last-child { margin-bottom: 0; }
#tip { position: fixed; display: none; pointer-events: none; max-width: 380px;
  background: #191919; color: #ffffff; font-size: 13px; line-height: 1.4;
  padding: 6px 10px; border-radius: 4px; }
@media print { body { background: #ffffff; } section, .tile { break-inside: avoid; } }
)---"

# Show the title attribute of a bar or dot next to the pointer.
JS <- r"---(
const tip = document.getElementById("tip");
document.addEventListener("mousemove", (event) => {
  const mark = event.target.closest("svg [title]");
  tip.style.display = mark ? "block" : "none";
  if (!mark) return;
  tip.textContent = mark.getAttribute("title");
  const x = Math.min(event.clientX + 14, window.innerWidth - tip.offsetWidth - 8);
  const y = Math.min(event.clientY + 14, window.innerHeight - tip.offsetHeight - 8);
  tip.style.left = x + "px";
  tip.style.top = y + "px";
});
)---"

html_table <- function(data, class = NULL, header = TRUE) {
  if (nrow(data) > MAX_TABLE || ncol(data) > MAX_TABLE) {
    die(glue(
      "a table of {nrow(data)} rows and {ncol(data)} columns does not belong in ",
      "the HTML. Put it in the Excel file."
    ))
  }
  rows <- data |> pmap(\(...) tags$tr(map(list(...), tags$td)))
  tags$table(
    class = class,
    if (header) tags$thead(tags$tr(map(names(data), tags$th))),
    tags$tbody(rows)
  )
}

tile <- function(name, value, note) {
  div(
    class = "tile",
    div(class = "name", name), div(class = "value", value), div(class = "note", note)
  )
}

make_html <- function(runs, samples, checks, status, xlsx) {
  total <- runs |> mutate(all = "all") |> pool_runs(all)
  n_high <- sum(samples$pct_discarded > WARN_PCT)
  q30 <- \(part, whole) sprintf("%.1f%%", 100 * sum(runs[[part]]) / sum(runs[[whole]]))
  days <- runs$started |> str_sub(1, 10) |> discard(is.na) |> range() |> unique()
  projects <- runs$project |> discard(is.na) |> unique() |> str_sort(numeric = TRUE)

  check_table <- checks |>
    transmute(
      Check = name,
      Result = map(ok, \(x) {
        span(class = if (x) "mark ok" else "mark check", if (x) "OK" else "CHECK")
      }),
      Detail = text
    )
  before_after <- tribble(
    ~" ", ~Before, ~After,
    "Read pairs", fmt_int(total$pairs_in), fmt_int(total$pairs_kept),
    "Bases (Gb)", fmt_gb(total$gb_in), fmt_gb(total$gb_kept),
    "Q30, R1", q30("q30_before_r1", "total_bases_before_r1"),
    q30("q30_after_r1", "total_bases_after_r1"),
    "Q30, R2", q30("q30_before_r2", "total_bases_before_r2"),
    q30("q30_after_r2", "total_bases_after_r2")
  )
  details <- tribble(
    ~name, ~value,
    "Directory", getwd(),
    "Projects", if (length(projects) > 0) str_c(projects, collapse = ", ") else "unknown",
    "Run dates", if (length(days) > 0) str_c(days, collapse = " to ") else "unknown",
    "Adapter kit", list_values(runs$kit),
    "Read length", list_values(str_c(runs$read_length, " bp")),
    "Versions", glue(
      "rmAdapt.sh {list_values(runs$rmadapt_version)}; ",
      "chelae {list_values(runs$chelae_version)}"
    )
  )

  title <- glue("rmAdapt QC: {path_file(getwd())}")
  body <- tags$main(
    h1(title),
    div(class = "sub", glue(
      "{plural(nrow(samples), 'sample')}, {plural(n_distinct(runs$flowcell), 'flowcell')}, ",
      "{plural(nrow(runs), 'lane')}. Report made {format(Sys.time(), '%Y-%m-%d %H:%M')}."
    )),
    div(
      class = "tiles",
      tile("Runs finished", glue("{status$n_done} of {status$n_all}"), "one run per lane"),
      tile("Pairs discarded", fmt_pct(total$pct_discarded), fmt_count(total$pairs_discarded)),
      tile("Pairs kept", fmt_count(total$pairs_kept), glue("of {fmt_count(total$pairs_in)}")),
      tile(
        glue("Samples above {WARN_PCT}%"), glue("{n_high} of {nrow(samples)}"),
        "pairs discarded"
      )
    ),
    tags$section(h2("Checks"), html_table(check_table)),
    tags$section(h2("Samples"), HTML(make_plot(samples, runs))),
    tags$section(h2("Before and after"), html_table(before_after, class = "numbers")),
    tags$section(h2("Run details"), html_table(details, header = FALSE)),
    tags$section(
      h2("Notes"),
      p(
        "A pair is discarded if adapter is found in either mate. That happens when the ",
        "insert is shorter than the read. Kept reads are not modified."
      ),
      p(
        "The numbers for each sample, flowcell and lane are in ",
        a(href = path_file(xlsx), path_file(xlsx), .noWS = "after"),
        ", with job IDs, nodes, run times and file paths. The sheet Columns explains ",
        "every column."
      )
    )
  )
  str_c(
    "<!DOCTYPE html>\n<html lang=\"en\">\n<head>\n<meta charset=\"utf-8\">\n",
    "<meta name=\"viewport\" content=\"width=device-width, initial-scale=1\">\n",
    "<title>", htmlEscape(title), "</title>\n<style>", CSS, "</style>\n</head>\n<body>\n",
    as.character(body),
    "\n<div id=\"tip\"></div>\n<script>", JS, "</script>\n</body>\n</html>\n"
  )
}

# ---------------------------------------------------------------------------
# Excel
# ---------------------------------------------------------------------------

COLUMNS <- tribble(
  ~column, ~format, ~meaning,
  "sample", "", "Name of the Sample_ directory of R1, or the file name without lane",
  "flowcell", "", "First directory below FASTQ in the R1 path",
  "project", "", "Name of the Project_ directory of R1",
  "lane", "", "Lane in the R1 file name",
  "runs", "#,##0", "Number of rmAdapt.sh runs, one for each lane",
  "flowcells", "#,##0", "Number of flowcells",
  "pairs_in", "#,##0", "Read pairs in the input",
  "pairs_kept", "#,##0", "Read pairs without adapter, written to the output",
  "pairs_discarded", "#,##0", "Read pairs with adapter in either mate",
  "pct_discarded", "0.00", "Percent of pairs discarded",
  "pct_lane_min", "0.00", "Lowest percent discarded of a single lane",
  "pct_lane_max", "0.00", "Highest percent discarded of a single lane",
  "diff_from_sample", "0.00",
  "Percent discarded of the lane minus that of the whole sample, in percentage points",
  "gb_in", "#,##0.0", "Bases in the input, in billions, R1 plus R2",
  "gb_kept", "#,##0.0", "Bases in the output, in billions, R1 plus R2",
  "q30_in", "0.0", "Percent of input bases with quality 30 or more",
  "q30_kept", "0.0", "Percent of output bases with quality 30 or more",
  "read_length", "0", "Read length in bp",
  "kit", "", "Adapter kit used",
  "adapter_source", "", "user: given with -k; detected_kit or detected_fasta: from chelae detect",
  "adapter_found", "", "Pairs with adapter of each kit among the first pairs, from the log",
  "kit_check", "",
  glue("match: at least {100 * KIT_SHARE}% of the adapter found is from the kit used"),
  "job", "", "SLURM job ID",
  "node", "", "Node the run used",
  "started", "", "Start time",
  "minutes", "0.0", "Run time in minutes",
  "rmadapt_version", "", "Version of rmAdapt.sh",
  "chelae_version", "", "Version of chelae",
  "r1", "", "R1 input file",
  "r2", "", "R2 input file",
  "output_dir", "", "Directory of the output files",
  "log", "", "Log file",
  "status", "",
  "FAILED: reported an error; UNFINISHED: still going or killed; MISSING: never run"
)

add_sheet <- function(book, name, data) {
  unknown <- setdiff(names(data), COLUMNS$column)
  if (name != "Columns" && length(unknown) > 0) {
    die(glue("column {unknown[1]} of sheet {name} is not explained in COLUMNS."))
  }
  rows <- seq_len(nrow(data)) + 1
  openxlsx::addWorksheet(book, name)
  openxlsx::writeData(
    book, name, data, withFilter = TRUE,
    headerStyle = openxlsx::createStyle(
      textDecoration = "bold", fgFill = "#E7E7E7", border = "bottom"
    )
  )
  openxlsx::freezePane(book, name, firstRow = TRUE, firstCol = TRUE)
  widths <- data |>
    imap_dbl(\(x, header) max(str_length(c(header, as.character(x))), na.rm = TRUE)) |>
    pmin(60)
  # Numbers are shorter once formatted than as text.
  numeric <- map_lgl(data, is.numeric)
  widths[numeric] <- pmax(str_length(names(data)[numeric]), 13)
  openxlsx::setColWidths(book, name, cols = seq_along(data), widths = widths + 3)
  walk(which(numeric), \(col) {
    format <- COLUMNS$format[COLUMNS$column == names(data)[col]]
    openxlsx::addStyle(
      book, name, openxlsx::createStyle(numFmt = format), rows = rows, cols = col
    )
  })
  if ("pct_discarded" %in% names(data)) {
    openxlsx::conditionalFormatting(
      book, name,
      cols = which(names(data) == "pct_discarded"), rows = rows,
      rule = glue(">{WARN_PCT}"), style = openxlsx::createStyle(bgFill = "#FCD9C6")
    )
  }
}

write_excel <- function(runs, samples, status, file) {
  book <- openxlsx::createWorkbook()
  openxlsx::modifyBaseFont(book, fontName = "Arial", fontSize = 10)
  # Without a window size of its own, Excel for Mac opens the file full screen.
  book$workbook$bookViews <- str_c(
    "<bookViews><workbookView xWindow=\"4000\" yWindow=\"3000\" ",
    "windowWidth=\"32000\" windowHeight=\"20000\"/></bookViews>"
  )

  numbers <- c(
    "pairs_in", "pairs_kept", "pairs_discarded", "pct_discarded",
    "pct_lane_min", "pct_lane_max", "gb_in", "gb_kept", "q30_in", "q30_kept"
  )
  sample_table <- samples |>
    arrange(desc(pct_discarded)) |>
    select(sample, runs, flowcells, all_of(numbers))
  flowcell_table <- runs |>
    pool_runs(sample, flowcell) |>
    arrange(sample, flowcell) |>
    select(sample, flowcell, runs, all_of(numbers))
  lane_table <- runs |>
    mutate(
      gb_in = bases_in / 1e9,
      gb_kept = bases_out / 1e9,
      q30_in = 100 * (q30_before_r1 + q30_before_r2) / bases_in,
      q30_kept = 100 * (q30_after_r1 + q30_after_r2) / bases_out
    ) |>
    arrange(sample, flowcell, lane) |>
    select(
      sample, flowcell, project, lane, pairs_in, pairs_kept, pairs_discarded,
      pct_discarded, diff_from_sample, gb_in, gb_kept, q30_in, q30_kept,
      read_length, kit, adapter_source, adapter_found, kit_check, job, node,
      started, minutes, rmadapt_version, chelae_version, r1, r2, output_dir, log
    )
  add_sheet(book, "Samples", sample_table)
  add_sheet(book, "Flowcells", flowcell_table)
  add_sheet(book, "Lanes", lane_table)
  if (nrow(status$not_done) > 0) {
    add_sheet(book, "Not_done", status$not_done)
  }
  add_sheet(book, "Columns", COLUMNS |> select(column, meaning))
  # openxlsx links every sheet to drawings that it does not write. Excel ignores
  # that, but Python (openpyxl, pandas) cannot open such a file.
  book$worksheets_rels <- book$worksheets_rels |>
    map(\(links) str_subset(links, "drawing", negate = TRUE))
  openxlsx::saveWorkbook(book, file, overwrite = TRUE)
}

# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2) {
  message("Usage: Rscript qcReport.R STATUS PREFIX. Use qcReport.sh instead.")
  quit(save = "no", status = 2)
}
html <- str_c(args[2], ".html")
xlsx <- str_c(args[2], ".xlsx")

status <- read_status(args[1])
runs <- read_runs(getwd())

# Drop the IGO number from the names in the plot if they stay different.
samples <- runs |>
  pool_runs(sample) |>
  mutate(label = str_remove(sample, "_IGO_.*$"))
if (n_distinct(samples$label) < nrow(samples)) {
  samples <- samples |> mutate(label = sample)
}
runs <- runs |>
  left_join(
    samples |> select(sample, label, pct_sample = pct_discarded), by = "sample"
  ) |>
  mutate(diff_from_sample = pct_discarded - pct_sample)

checks <- list(
  "Runs finished" = check_done(status),
  "Pairs discarded" = check_discarded(samples, runs),
  "Adapter kit" = check_kit(runs),
  "Lanes agree" = check_lanes(runs),
  "Same settings" = check_settings(runs)
) |>
  imap(\(x, name) tibble(name = name, ok = x$ok, text = as.character(x$text))) |>
  list_rbind()

page <- make_html(runs, samples, checks, status, xlsx)
write_excel(runs, samples, status, xlsx)
write_file(page, html)

to_check <- checks |> filter(!ok) |> pull(name)
if (length(to_check) == 0) {
  to_check <- "nothing"
}
cat(str_c(c(
  glue("Runs finished:  {status$n_done} of {status$n_all}"),
  glue("To check:       {str_c(to_check, collapse = ', ')}"),
  glue("Report:         {path_abs(html)}"),
  glue("Tables:         {path_abs(xlsx)}")
), "\n"), sep = "")
