#!/usr/bin/env Rscript
### PURPOSE OF THIS SCRIPT
## Merge feature assignment and mutation counts tables via DuckDB, automatically
## switching to streaming `qname` hash-bucketed merge-aggregation when input size
## exceeds safe single-pass memory headroom.

# Load dependencies ------------------------------------------------------------

library(optparse)
library(duckdb)
library(DBI)
library(glue)
library(dplyr)
library(utils)


# Process CLI options ----------------------------------------------------------

option_list <- list(
  make_option(c("-g", "--genes"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to genes"),
  make_option(c("-e", "--exons"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to exons"),
  make_option(c("-b", "--exonbins"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to exonbins"),
  make_option(c("-t", "--transcripts"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to transcripts via featureCounts"),
  make_option(c("--frombam"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to transcripts from the transcriptome BAM"),
  make_option(c("--starjunc"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to junctions via STAR jI/jM tags"),
  make_option(c("--threeputr"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to 3'-UTRs"),
  make_option(c("-j", "--eej"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to exon-exon junctions"),
  make_option(c("--eij"), type = "logical",
              default = FALSE,
              help = "Whether reads were assigned to exon-intron junctions"),
  make_option(c("-o", "--output"), type = "character",
              default = NULL,
              help = "Deprecated; retained for CLI compatibility"),
  make_option(c("-c", "--cBoutput"), type = "character",
              default = NULL,
              help = "Path to per-sample cB CSV output"),
  make_option(c("-m", "--muttypes"), type = "character",
              help = "Comma-separated mutation types to retain in cB/cUP"),
  make_option(c("-s", "--sample"), type = "character",
              help = "Sample name"),
  make_option(c("--annotation"), type = "character",
              default = NULL,
              help = "Path to annotation GTF file"),
  make_option(c("--makecB"), type = "logical",
              default = FALSE,
              help = "Whether to create a summarized cB CSV output"),
  make_option(c("--makecUP"), type = "logical",
              default = FALSE,
              help = "Whether to create a summarized cUP CSV output"),
  make_option(c("--makeArrow"), type = "logical",
              default = FALSE,
              help = "Whether to create a Hive-partitioned Parquet file output"),
  make_option(c("--cUPoutput"), type = "character",
              default = NULL,
              help = "Path to per-sample cUP CSV output"),
  make_option(c("--Arrowoutput"), type = "character",
              default = NULL,
              help = "Path to Arrow Parquet output"),
  make_option(c("--MaxMem"), type = "character",
              default = "8GB",
              help = "Max RAM usage to enforce in DuckDB"),
  make_option(c("--threads"), type = "integer",
              default = 1L,
              help = "Number of DuckDB execution threads"),
  make_option(c("--buckets"), type = "integer",
              default = 0L,
              help = "Number of qname hash buckets (0 = auto from input size vs MaxMem; 1 = single-pass)"),
  make_option(c("--counts_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to per-read mutation counts CSV(.gz)"),
  make_option(c("--genes_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts genes CORE file"),
  make_option(c("--exons_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts exons CORE file"),
  make_option(c("--transcripts_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts transcripts CORE file"),
  make_option(c("--exonbins_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts exonbins CORE file"),
  make_option(c("--tec_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to read_to_transcripts CSV file"),
  make_option(c("--junc_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to read_to_junctions CSV(.gz) file"),
  make_option(c("--threeputr_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts 3'-UTR CORE file"),
  make_option(c("--eej_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts eej CORE file"),
  make_option(c("--eij_input"), type = "character",
              default = NULL,
              help = "Optional explicit path to featureCounts eij CORE file")
)

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

message("opt contents:\n",
        paste(capture.output(str(opt)), collapse = "\n"))

sql_path <- function(p) {
  gsub("'", "''", gsub("\\\\", "/", p))
}

resolve_path <- function(explicit_val, fallback_val) {
  if (!is.null(explicit_val) && nzchar(explicit_val)) explicit_val else fallback_val
}


# Ephemeral DuckDB setup (spills safely to output filesystem, cleaned on exit) ----

parse_max_mem_gb <- function(raw_mem) {
  if (is.null(raw_mem) || !nzchar(trimws(raw_mem))) return(8.0)
  s <- toupper(trimws(raw_mem))
  m <- regexec("^([0-9]+(?:\\.[0-9]+)?)\\s*([KMGT]I?B?)?$", s)
  parts <- regmatches(s, m)[[1]]
  if (length(parts) < 2L) return(8.0)
  val <- as.numeric(parts[2])
  unit <- if (length(parts) >= 3L) parts[3] else "B"
  mult <- switch(unit,
    "T" = 1000.0, "TB" = 1000.0, "TIB" = 1024.0,
    "G" = 1.0,    "GB" = 1.0,    "GIB" = 1.073741824,
    "M" = 1e-3,   "MB" = 1e-3,   "MIB" = 1.048576e-3,
    "K" = 1e-6,   "KB" = 1e-6,   "KIB" = 1.024e-6,
    1e-9
  )
  val * mult
}

next_pow2 <- function(n) {
  n <- max(2L, as.integer(ceiling(n)))
  as.integer(2^ceiling(log2(n)))
}

estimate_effective_input_gb <- function(paths) {
  tot_bytes <- 0.0
  for (p in paths) {
    if (!is.null(p) && nzchar(p) && file.exists(p)) {
      sz <- as.numeric(file.info(p)$size)
      if (!is.na(sz) && sz > 0) {
        mult <- if (grepl("\\.(gz|bgz)$", p, ignore.case = TRUE)) 6.0 else 1.0
        tot_bytes <- tot_bytes + (sz * mult)
      }
    }
  }
  tot_bytes / 1e9
}

anchor_out <- if (!is.null(opt$cBoutput) && nzchar(opt$cBoutput)) {
  opt$cBoutput
} else if (!is.null(opt$Arrowoutput) && nzchar(opt$Arrowoutput)) {
  opt$Arrowoutput
} else if (!is.null(opt$cUPoutput) && nzchar(opt$cUPoutput)) {
  opt$cUPoutput
} else {
  NULL
}
scratch_parent <- if (!is.null(anchor_out)) dirname(anchor_out) else tempdir()
dir.create(scratch_parent, recursive = TRUE, showWarnings = FALSE)

tmp_db_dir <- tempfile(pattern = paste0(".duckdb_", opt$sample, "_"), tmpdir = scratch_parent)
dir.create(tmp_db_dir, recursive = TRUE, showWarnings = FALSE)

mem_gb         <- parse_max_mem_gb(opt$MaxMem)
req_threads    <- max(1L, as.integer(opt$threads))
mem_thread_cap <- max(1L, as.integer(floor(mem_gb / 3.0)))
eff_threads    <- min(req_threads, mem_thread_cap)
part_threads   <- max(1L, min(eff_threads, as.integer(floor(mem_gb / 2.0))))

con <- NULL
open_duckdb_session <- function() {
  if (!is.null(con)) {
    try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
    con <<- NULL
  }
  unlink(list.files(tmp_db_dir, full.names = TRUE, all.files = TRUE, no.. = TRUE),
         recursive = TRUE, force = TRUE)
  db_path <- file.path(tmp_db_dir, paste0(opt$sample, ".duckdb"))
  new_con <- dbConnect(duckdb(), dbdir = db_path, read_only = FALSE)
  dbExecute(new_con, glue("SET memory_limit='{opt$MaxMem}';"))
  dbExecute(new_con, glue("SET threads={eff_threads};"))
  dbExecute(new_con, glue("SET temp_directory='{sql_path(tmp_db_dir)}';"))
  dbExecute(new_con, "SET preserve_insertion_order=false;")
  # Lock join order so `muts` always streams on the probe side (prevents DuckDB from
  # underestimating `.csv.gz` cardinality and flipping LEFT JOIN into RIGHT HASH_JOIN).
  dbExecute(new_con, "SET disabled_optimizers='join_order';")
  new_con
}

cleanup_duckdb <- local({
  cleaned <- FALSE
  function(...) {
    if (!cleaned) {
      cleaned <<- TRUE
      if (!is.null(con)) {
        try(dbDisconnect(con, shutdown = TRUE), silent = TRUE)
      }
      unlink(tmp_db_dir, recursive = TRUE, force = TRUE)
    }
  }
})
reg.finalizer(environment(), cleanup_duckdb, onexit = TRUE)

con <- open_duckdb_session()


# Build active feature descriptors ---------------------------------------------

counts_path <- resolve_path(opt$counts_input, glue("results/counts/{opt$sample}_counts.csv.gz"))

make_fc_descriptor <- function(id, alias, path, col_name, label) {
  list(
    id       = id,
    alias    = alias,
    label    = label,
    path     = as.character(path),
    src_cols = col_name,
    out_cols = col_name,
    src_sql  = as.character(glue("
      SELECT qname,
             REPLACE({col_name}, ',', '+') AS {col_name}
      FROM read_csv_auto('{sql_path(path)}',
                         header = FALSE,
                         delim  = '\t',
                         columns = {{'qname':'VARCHAR', 'status':'VARCHAR', 'nhits':'INT', '{col_name}':'VARCHAR'}})
      WHERE nhits > 0
    "))
  )
}

active_feats <- list()

if (isTRUE(opt$genes)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "genes", "g",
    resolve_path(opt$genes_input, glue("./results/featurecounts_genes/{opt$sample}.s.bam.featureCounts")),
    "GF", "genes"
  )
}

if (isTRUE(opt$exons)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "exons", "e",
    resolve_path(opt$exons_input, glue("./results/featurecounts_exons/{opt$sample}.s.bam.featureCounts")),
    "XF", "exons"
  )
}

if (isTRUE(opt$transcripts)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "fc_transcripts", "tr",
    resolve_path(opt$transcripts_input, glue("./results/featurecounts_transcripts/{opt$sample}.s.bam.featureCounts")),
    "transcripts", "featureCounts transcripts"
  )
}

if (isTRUE(opt$exonbins)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "exonbins", "eb",
    resolve_path(opt$exonbins_input, glue("./results/featurecounts_exonbins/{opt$sample}.s.bam.featureCounts")),
    "exon_bin", "exonbins"
  )
}

if (isTRUE(opt$frombam)) {
  tec_path <- as.character(resolve_path(opt$tec_input, glue("./results/read_to_transcripts/{opt$sample}.csv")))
  active_feats[[length(active_feats) + 1L]] <- list(
    id       = "transcripts",
    alias    = "t",
    label    = "TEC",
    path     = tec_path,
    src_cols = "bamfile_transcripts",
    out_cols = "TEC",
    src_sql  = as.character(glue("
      SELECT qname,
             bamfile_transcripts
      FROM read_csv_auto(
        '{sql_path(tec_path)}',
        header = TRUE,
        types = {{'qname': 'VARCHAR', 'bamfile_transcripts': 'VARCHAR'}}
      )
    "))
  )
}

if (isTRUE(opt$starjunc)) {
  junc_path <- as.character(resolve_path(opt$junc_input, glue("./results/read_to_junctions/{opt$sample}.csv.gz")))
  active_feats[[length(active_feats) + 1L]] <- list(
    id       = "starjunc",
    alias    = "sj",
    label    = "junctions",
    path     = junc_path,
    src_cols = c("junction_start", "junction_end"),
    out_cols = c("junction_start", "junction_end"),
    src_sql  = as.character(glue("
      SELECT qname,
             junction_start,
             junction_end
      FROM read_csv_auto(
        '{sql_path(junc_path)}',
        header = TRUE,
        types = {{'qname': 'VARCHAR', 'junction_start': 'VARCHAR', 'junction_end': 'VARCHAR'}}
      )
    "))
  )
}

if (isTRUE(opt$threeputr)) {
  pe_3utr <- glue("./results/featurecounts_3utr/{opt$sample}_informative.bam.featureCounts")
  se_3utr <- glue("./results/featurecounts_3utr/{opt$sample}.s.bam.featureCounts")
  default_utr <- if (file.exists(pe_3utr)) pe_3utr else se_3utr
  utr_path <- resolve_path(opt$threeputr_input, default_utr)
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "threeputr", "tpu", utr_path, "threepUTR", "3'-UTR"
  )
}

if (isTRUE(opt$eej)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "eej", "eej",
    resolve_path(opt$eej_input, glue("./results/featurecounts_eej/{opt$sample}.s.bam.featureCounts")),
    "ee_junction_id", "eej"
  )
}

if (isTRUE(opt$eij)) {
  active_feats[[length(active_feats) + 1L]] <- make_fc_descriptor(
    "eij", "eij",
    resolve_path(opt$eij_input, glue("./results/featurecounts_eij/{opt$sample}.s.bam.featureCounts")),
    "ei_junction_id", "eij"
  )
}

feature_cols <- if (length(active_feats) > 0L) {
  unlist(lapply(active_feats, function(f) f$out_cols), use.names = FALSE)
} else {
  character()
}

mut_cols         <- trimws(strsplit(opt$muttypes, ",")[[1]])
base_cols        <- unique(paste0("n", substr(mut_cols, 1, 1)))
quoted_mut_cols  <- as.character(DBI::dbQuoteIdentifier(con, mut_cols))
quoted_base_cols <- as.character(DBI::dbQuoteIdentifier(con, base_cols))
quoted_feat_cols <- if (length(feature_cols) > 0L) as.character(DBI::dbQuoteIdentifier(con, feature_cols)) else character()
sel_cols         <- c(quoted_mut_cols, quoted_base_cols)
raw_sel_names    <- c(mut_cols, base_cols)
sample_lit       <- as.character(DBI::dbQuoteString(con, opt$sample))


# Decide single-pass vs streaming hash-bucketed merge --------------------------

choose_bucket_count <- function() {
  if (length(active_feats) == 0L) return(1L)
  req_b <- as.integer(opt$buckets)
  if (!is.na(req_b) && req_b > 0L) {
    return(if (req_b == 1L) 1L else min(128L, next_pow2(req_b)))
  }
  all_paths <- c(counts_path, vapply(active_feats, function(f) f$path, character(1)))
  est_gb <- estimate_effective_input_gb(all_paths)
  target_bkt_gb <- max(0.05, 0.25 * mem_gb)
  if (est_gb <= target_bkt_gb) {
    return(1L)
  }
  min(64L, max(8L, next_pow2(ceiling(est_gb / target_bkt_gb))))
}


build_cb_single_pass <- function(conn) {
  dbExecute(conn, glue("
    CREATE OR REPLACE TEMP VIEW muts AS
      SELECT * FROM read_csv_auto(
        '{sql_path(counts_path)}',
        header = TRUE,
        types = {{'qname': 'VARCHAR', 'rname': 'VARCHAR', 'FR': 'VARCHAR', 'sj': 'VARCHAR'}}
      );
  "))

  select_fragments <- c("m.*")
  join_fragments   <- character()

  for (feat in active_feats) {
    cat(sprintf("Registering %s view...\n", feat$label))
    dbExecute(conn, glue("CREATE OR REPLACE TEMP VIEW {feat$id} AS {feat$src_sql};"))
    for (idx in seq_along(feat$src_cols)) {
      sc <- DBI::dbQuoteIdentifier(conn, feat$src_cols[[idx]])
      oc <- DBI::dbQuoteIdentifier(conn, feat$out_cols[[idx]])
      select_fragments <- c(
        select_fragments,
        sprintf("COALESCE(%s.%s, '__no_feature') AS %s", feat$alias, sc, oc)
      )
    }
    join_fragments <- c(
      join_fragments,
      sprintf("LEFT JOIN %s %s USING (qname)", feat$id, feat$alias)
    )
  }

  if (length(join_fragments) == 0L) {
    sql <- glue("
      CREATE OR REPLACE TEMP VIEW merged AS
      SELECT {paste(select_fragments, collapse = ',\n         ')}
      FROM   muts m;
    ")
  } else {
    sql <- glue("
      CREATE OR REPLACE TEMP VIEW merged AS
      SELECT {paste(select_fragments, collapse = ',\n         ')}
      FROM   muts m
      {paste(join_fragments, collapse = '\n    ')};
    ")
  }
  cat(sql, "\n")
  dbExecute(conn, sql)

  feat_clause <- if (length(quoted_feat_cols) > 0L) {
    paste0(", ", paste(quoted_feat_cols, collapse = ", "))
  } else {
    ""
  }
  dbExecute(conn, glue("
    CREATE OR REPLACE TEMP TABLE cB AS
      SELECT {sample_lit} AS sample,
             rname, sj{feat_clause},
             {paste(sel_cols, collapse = ', ')},
             COUNT(*) AS n
      FROM   merged
      GROUP  BY ALL;
  "))
}


build_cb_bucketed <- function(conn, n_buckets) {
  bmask <- as.integer(n_buckets - 1L)
  bkt_root <- file.path(tmp_db_dir, "buckets")
  unlink(bkt_root, recursive = TRUE, force = TRUE)
  dir.create(bkt_root, recursive = TRUE, showWarnings = FALSE)

  cat(sprintf("Partitioning inputs into %d qname-hash buckets (streaming O(1) RAM)...\n", n_buckets))
  dbExecute(conn, glue("SET threads={part_threads};"))

  csv_copy_opts <- "FORMAT CSV, PARTITION_BY (_bkt), HEADER FALSE, DELIMITER '\t', QUOTE '\"', ESCAPE '\"', NULL '\\N'"

  # 1) Partition muts (only qname, rname, sj, and requested mut/base count columns)
  cast_sel_sql <- paste(
    sprintf("CAST(%s AS BIGINT) AS %s", sel_cols, sel_cols),
    collapse = ", "
  )
  dbExecute(conn, glue("
    COPY (
      SELECT qname, rname, sj,
             {cast_sel_sql},
             CAST(hash(qname) & {bmask} AS INTEGER) AS _bkt
      FROM read_csv_auto(
        '{sql_path(counts_path)}',
        header = TRUE,
        types = {{'qname': 'VARCHAR', 'rname': 'VARCHAR', 'FR': 'VARCHAR', 'sj': 'VARCHAR'}}
      )
    ) TO '{sql_path(file.path(bkt_root, 'muts'))}' ({csv_copy_opts});
  "))

  # 2) Partition each active feature view
  for (feat in active_feats) {
    cat(sprintf("Partitioning %s view...\n", feat$label))
    q_src <- paste(DBI::dbQuoteIdentifier(conn, feat$src_cols), collapse = ", ")
    dbExecute(conn, glue("
      COPY (
        SELECT qname, {q_src},
               CAST(hash(qname) & {bmask} AS INTEGER) AS _bkt
        FROM ({feat$src_sql}) _src
      ) TO '{sql_path(file.path(bkt_root, feat$id))}' ({csv_copy_opts});
    "))
  }

  # 3) Join + GROUP BY ALL one bucket at a time and immediately delete each bucket's files
  dbExecute(conn, glue("SET threads={eff_threads};"))

  feat_schema_defs <- if (length(quoted_feat_cols) > 0L) {
    paste0(", ", paste(sprintf("%s VARCHAR", quoted_feat_cols), collapse = ", "))
  } else {
    ""
  }
  sel_schema_defs <- paste(sprintf("%s BIGINT", sel_cols), collapse = ", ")

  dbExecute(conn, glue("
    CREATE OR REPLACE TEMP TABLE cB_partials (
      rname VARCHAR,
      sj VARCHAR{feat_schema_defs},
      {sel_schema_defs},
      n BIGINT
    );
  "))

  mut_col_spec <- paste0(
    "{'qname':'VARCHAR', 'rname':'VARCHAR', 'sj':'VARCHAR', ",
    paste(sprintf("'%s':'BIGINT'", raw_sel_names), collapse = ", "),
    "}"
  )

  select_feat_sqls <- character()
  join_sqls        <- character()
  for (feat in active_feats) {
    b_view <- paste0("b_", feat$id)
    for (idx in seq_along(feat$src_cols)) {
      sc <- DBI::dbQuoteIdentifier(conn, feat$src_cols[[idx]])
      oc <- DBI::dbQuoteIdentifier(conn, feat$out_cols[[idx]])
      select_feat_sqls <- c(
        select_feat_sqls,
        sprintf("COALESCE(%s.%s, '__no_feature') AS %s", feat$alias, sc, oc)
      )
    }
    join_sqls <- c(
      join_sqls,
      sprintf("LEFT JOIN %s %s USING (qname)", b_view, feat$alias)
    )
  }

  m_sel_cols <- paste(sprintf("m.%s", sel_cols), collapse = ", ")
  feat_proj_clause <- if (length(select_feat_sqls) > 0L) {
    paste0(",\n               ", paste(select_feat_sqls, collapse = ",\n               "))
  } else {
    ""
  }

  for (b in 0:(n_buckets - 1L)) {
    m_bdir  <- file.path(bkt_root, "muts", paste0("_bkt=", b))
    m_files <- if (dir.exists(m_bdir)) list.files(m_bdir, pattern = "\\.csv$", full.names = TRUE) else character()

    if (length(m_files) > 0L) {
      m_glob <- sql_path(file.path(m_bdir, "*.csv"))
      dbExecute(conn, glue("
        CREATE OR REPLACE TEMP VIEW b_muts AS
          SELECT * FROM read_csv(
            '{m_glob}',
            header = FALSE, delim = '\t', quote = '\"', escape = '\"', nullstr = '\\N',
            columns = {mut_col_spec}
          );
      "))

      for (feat in active_feats) {
        b_view <- paste0("b_", feat$id)
        f_bdir <- file.path(bkt_root, feat$id, paste0("_bkt=", b))
        f_files <- if (dir.exists(f_bdir)) list.files(f_bdir, pattern = "\\.csv$", full.names = TRUE) else character()
        if (length(f_files) > 0L) {
          f_glob <- sql_path(file.path(f_bdir, "*.csv"))
          f_col_spec <- paste0(
            "{'qname':'VARCHAR', ",
            paste(sprintf("'%s':'VARCHAR'", feat$src_cols), collapse = ", "),
            "}"
          )
          dbExecute(conn, glue("
            CREATE OR REPLACE TEMP VIEW {b_view} AS
              SELECT * FROM read_csv(
                '{f_glob}',
                header = FALSE, delim = '\t', quote = '\"', escape = '\"', nullstr = '\\N',
                columns = {f_col_spec}
              );
          "))
        } else {
          empty_cols <- paste(
            sprintf("CAST(NULL AS VARCHAR) AS %s", DBI::dbQuoteIdentifier(conn, feat$src_cols)),
            collapse = ", "
          )
          dbExecute(conn, glue("
            CREATE OR REPLACE TEMP VIEW {b_view} AS
              SELECT CAST(NULL AS VARCHAR) AS qname, {empty_cols}
              WHERE FALSE;
          "))
        }
      }

      dbExecute(conn, glue("
        INSERT INTO cB_partials
          SELECT m.rname, m.sj{feat_proj_clause},
                 {m_sel_cols},
                 COUNT(*) AS n
          FROM   b_muts m
          {paste(join_sqls, collapse = '\n          ')}
          GROUP  BY ALL;
      "))
    }

    unlink(m_bdir, recursive = TRUE, force = TRUE)
    for (feat in active_feats) {
      unlink(file.path(bkt_root, feat$id, paste0("_bkt=", b)), recursive = TRUE, force = TRUE)
    }
  }

  unlink(bkt_root, recursive = TRUE, force = TRUE)

  feat_clause <- if (length(quoted_feat_cols) > 0L) {
    paste0(", ", paste(quoted_feat_cols, collapse = ", "))
  } else {
    ""
  }
  dbExecute(conn, glue("
    CREATE OR REPLACE TEMP TABLE cB AS
      SELECT {sample_lit} AS sample,
             rname, sj{feat_clause},
             {paste(sel_cols, collapse = ', ')},
             CAST(SUM(n) AS BIGINT) AS n
      FROM   cB_partials
      GROUP  BY ALL;
  "))
  dbExecute(conn, "DROP TABLE cB_partials;")
}


#### Build cB (shared by CSV cB, Hive Parquet, and algebraic cUP rollup) ####

need_summary <- isTRUE(opt$makecB) || isTRUE(opt$makeArrow) || isTRUE(opt$makecUP)

if (need_summary) {
  n_bkt <- choose_bucket_count()
  run_with_buckets <- function(k_try) {
    if (k_try <= 1L) {
      build_cb_single_pass(con)
    } else {
      build_cb_bucketed(con, k_try)
    }
  }

  tryCatch(
    run_with_buckets(n_bkt),
    error = function(err) {
      msg <- conditionMessage(err)
      is_oom <- grepl("Out of Memory|failed to pin|could not allocate", msg, ignore.case = TRUE)
      if (is_oom && n_bkt < 64L && length(active_feats) > 0L) {
        fallback_k <- min(64L, max(16L, next_pow2(n_bkt * 4L)))
        message(sprintf(
          "DuckDB memory_limit ('%s') reached at buckets=%d; retrying with %d qname-hash buckets...",
          opt$MaxMem, n_bkt, fallback_k
        ))
        con <<- open_duckdb_session()
        build_cb_bucketed(con, fallback_k)
      } else {
        stop(err)
      }
    }
  )
}


#### Write per-sample cB ####

if (!is.null(opt$cBoutput) && nzchar(opt$cBoutput)) {
  dir.create(dirname(opt$cBoutput), recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(opt$makecB)) {
    dbExecute(con, glue("
      COPY cB TO '{sql_path(opt$cBoutput)}' (FORMAT CSV, HEADER);
    "))
  } else {
    write.csv(tibble(), file = opt$cBoutput)
  }
}


#### Write Hive-partitioned Arrow Parquet dataset ####
# Retains `sample` column inside part-0.parquet and Snappy compression
# for 100% backwards compatibility with all versions of EZbakR.

if (isTRUE(opt$makeArrow) && !is.null(opt$Arrowoutput) && nzchar(opt$Arrowoutput)) {
  dir.create(dirname(opt$Arrowoutput), recursive = TRUE, showWarnings = FALSE)
  dbExecute(con, glue("
    COPY cB TO '{sql_path(opt$Arrowoutput)}' (FORMAT PARQUET, COMPRESSION snappy);
  "))
}


#### Write per-sample cUP ####

if (!is.null(opt$cUPoutput) && nzchar(opt$cUPoutput)) {
  dir.create(dirname(opt$cUPoutput), recursive = TRUE, showWarnings = FALSE)
  if (isTRUE(opt$makecUP)) {
    group_cols      <- c(as.character(DBI::dbQuoteIdentifier(con, "rname")), quoted_feat_cols, quoted_mut_cols)
    group_by_clause <- paste(group_cols, collapse = ", ")
    avg_fragments   <- paste(
      sprintf("SUM(CAST(%s AS DOUBLE) * n) / SUM(n) AS %s", quoted_base_cols, quoted_base_cols),
      collapse = ",\n           "
    )

    select_clause <- glue("
      {sample_lit} AS sample,
      {group_by_clause},
      {avg_fragments},
      CAST(SUM(n) AS BIGINT) AS n
    ")

    dbExecute(con, glue("
      CREATE OR REPLACE TEMP TABLE cUP AS
      SELECT {select_clause}
      FROM   cB
      GROUP  BY {group_by_clause};
    "))

    dbExecute(con, glue("
      COPY cUP TO '{sql_path(opt$cUPoutput)}' (FORMAT CSV, HEADER);
    "))
  } else {
    write.csv(tibble(), file = opt$cUPoutput)
  }
}

cleanup_duckdb()
