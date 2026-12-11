# ============================================================
# endothelium_arms.R
#
# Przetwarzanie danych śródbłonka (tylko kontrole) — ARM10–ARM14
# Styl i format wyjścia identyczny z main.R (SYMBOL + kolumny próbek, log2).
#
# ARM10 — Illumina HumanHT-12 v4      GSE87295    HUVEC   n_bio=5   waga=√5
# ARM11 — Illumina HiSeq 2000 RNA-seq GSE116428   HUVEC   n_bio=15  waga=√15  (GSM3231495 wykluczona po QC)
# ARM12 — Affymetrix HG-U133A         E-MEXP-455  HDMEC   n_bio=4   waga=√4  (BEC ex vivo)
# ARM13 — bulk RNA-seq                GSE219078   HDMEC   n_bio=4   waga=√4
# ARM14 — Affymetrix HG-U133A         E-MEXP-167  HMVEC   n_bio=3   waga=√3  (CD31+ ex vivo)
#   ARM14 status „±”: CD31+ z tkanki tłuszczowej (ADASC), ex vivo, bez czystej hodowli —
#   przetwarzany, ale domyślnie NIE wchodzi do analizy (UZYJ_EMEXP167 w analizie głównej)
#
# Wymaga: najpierw bash download_endothelium.sh
# Uruchomienie:  Rscript endothelium_arms.R
#
# Funkcje pomocnicze (unify_gene_symbols, deduplicate_by_brightness,
# save_prelog2, safe_log2) są wczytywane z main.R BEZ uruchamiania
# przetwarzania ARM1–ARM9 (wczytywane są tylko definicje funkcji).
#
# Dla każdego ARM-a zapisywany jest też obiekt QC (przed/po normalizacji)
# w QC_output/qc_store/<ARM>.rds — używa go qc_all.R.
# ============================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")

suppressPackageStartupMessages({
  library(limma)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

# ── Wczytanie WYŁĄCZNIE definicji funkcji z main.R ──────────────
load_main_helpers <- function(path = "main.R") {
  if (!file.exists(path)) stop("Brak main.R w katalogu roboczym: ", getwd())
  exprs_all <- parse(path, encoding = "UTF-8")
  n <- 0
  for (e in exprs_all) {
    is_fun_def <- is.call(e) &&
      (identical(e[[1]], as.name("<-")) || identical(e[[1]], as.name("="))) &&
      is.call(e[[3]]) && identical(e[[3]][[1]], as.name("function"))
    is_const <- is.call(e) && identical(e[[1]], as.name("<-")) &&
      as.character(e[[2]]) %in% c("base_raw", "PLATFORM_TO_GPL")
    if (is_fun_def || is_const) { eval(e, envir = globalenv()); n <- n + 1 }
  }
  cat(paste0("  -> Wczytano z main.R ", n, " definicji (bez uruchamiania ARM-ów)\n"))
}
load_main_helpers()

dir.create("processed_data", showWarnings = FALSE)
dir.create("export_raw",     showWarnings = FALSE)
dir.create("QC_output/qc_store", recursive = TRUE, showWarnings = FALSE)

base_endo <- "."   # foldery GSE87295, GSE116428, GSE219078, E-MEXP-455, E-MEXP-167 w katalogu projektu

R.utils_gunzip <- function(f) {           # gunzip bez dodatkowych pakietów, zostawia .gz
  out <- sub("\\.gz$", "", f)
  if (file.exists(out)) return(invisible(out))
  con_in <- gzfile(f, "rb"); con_out <- file(out, "wb")
  while (length(buf <- readBin(con_in, "raw", 1e7)) > 0) writeBin(buf, con_out)
  close(con_in); close(con_out); invisible(out)
}

qc_store <- function(arm, pre, post, type, extra = list()) {
  obj <- c(list(arm = arm, pre = pre, post = post, type = type), extra)
  saveRDS(obj, file.path("QC_output/qc_store", paste0(arm, ".rds")))
  cat(paste0("    -> QC zapisane: QC_output/qc_store/", arm, ".rds\n"))
}

write_arm <- function(final_df, out_file, prelog_file, note, n_bio) {
  save_prelog2(
    mat      = {tmp <- final_df; tmp[, -1] <- 2^as.matrix(tmp[, -1]); tmp},
    filename = prelog_file,
    note     = note
  )
  write.csv(final_df, out_file, row.names = FALSE)
  cat(paste0("    -> Zapisano: ", out_file, "  (", nrow(final_df), " genów × ",
             ncol(final_df) - 1, " próbek)\n"))
  cat(paste0("    -> Waga Stouffera: sqrt(", n_bio, ") = ",
             round(sqrt(n_bio), 4), "\n"))
}


# ════════════════════════════════════════════════════════════════
# ARM10 — Illumina HumanHT-12 v4 (GSE87295), HUVEC, 5 kontroli
#
# IDAT → limma::read.idat (manifest .bgx) → detectionPValues
#      → neqc (normexp z sondami negatywnymi + quantile + log2)
#      → filtr detekcji p < 0.05 w ≥1 próbce → SYMBOL → najjaśniejsza sonda
# Normalizacja wykonywana WYŁĄCZNIE na 5 kontrolach (próbki GDM pominięte).
# ════════════════════════════════════════════════════════════════
process_arm10_gse87295 <- function() {
  cat("\n--- ARM10: GSE87295 (Illumina HumanHT-12 v4, HUVEC) ---\n")
  d <- file.path(base_endo, "GSE87295")
  gz <- list.files(d, pattern = "\\.idat\\.gz$", full.names = TRUE, ignore.case = TRUE)
  for (g in gz) R.utils_gunzip(g)
  idat <- list.files(d, pattern = "\\.idat$", full.names = TRUE, ignore.case = TRUE)
  bgx  <- list.files(d, pattern = "\\.bgx$",  full.names = TRUE, ignore.case = TRUE)
  if (length(idat) == 0) { cat("    !!! Brak plików IDAT w ", d, "\n"); return(NULL) }
  if (length(bgx)  == 0) { cat("    !!! Brak manifestu .bgx w ", d, "\n"); return(NULL) }
  cat(paste0("    Znaleziono ", length(idat), " IDAT\n"))

  tryCatch({
    x <- limma::read.idat(idat, bgx[1])
    gsm <- sub("^(GSM[0-9]+).*$", "\\1", basename(idat))
    colnames(x$E) <- gsm

    x$other$Detection <- limma::detectionPValues(x)
    status <- x$genes$Status
    cat(paste0("    -> Typy sond: ",
               paste(names(table(status)), table(status), sep = "=", collapse = ", "), "\n"))

    pre <- log2(pmax(x$E[status == "regular", , drop = FALSE], 1))

    y <- limma::neqc(x, offset = 16)        # normexp (sondy negatywne) + offset 16 + kwantyle + log2; usuwa sondy kontrolne
    det <- y$other$Detection
    expressed <- rowSums(det < 0.05) >= 1
    cat(paste0("    -> Po filtrze detekcji p < 0.05 (≥1 próbka): ",
               sum(expressed), " / ", nrow(y), "\n"))
    y <- y[expressed, ]

    probe_id <- if ("Probe_Id" %in% colnames(y$genes)) y$genes$Probe_Id else rownames(y$E)
    res <- data.frame(PROBEID = probe_id, SYMBOL = y$genes$Symbol,
                      y$E, check.names = FALSE, stringsAsFactors = FALSE)
    res <- res[!is.na(res$SYMBOL) & res$SYMBOL != "", ]
    final_df <- deduplicate_by_brightness(res)

    qc_store("ARM10_GSE87295", pre = pre, post = as.matrix(final_df[, -1]),
             type = "illumina",
             extra = list(n_detected = sum(expressed), n_total = length(expressed),
                          det_per_sample = colSums(x$other$Detection[status == "regular", , drop = FALSE] < 0.05)))
    write_arm(final_df, "processed_data/exp_illumina_ARM10_GSE87295.csv",
              "ctrl_ARM10_GSE87295.csv", "neqc linear (2^log2)", ncol(final_df) - 1)
  }, error = function(e) cat(paste0("    !!! BŁĄD ARM10: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# RNA-seq — wspólna funkcja dla ARM11 i ARM13
#
# featureCounts → (sumowanie runów technicznych w obrębie GSM)
#   → filtr CPM ≥ 1 w ≥ min_prop próbek → log2(CPM + 1)
#   → ENSEMBL/SYMBOL → najjaśniejszy wiersz per gen → unifikacja HGNC
# ════════════════════════════════════════════════════════════════
process_rnaseq_endo <- function(work_dir, label, arm, out_file, prelog_file,
                                min_cpm = 1, min_prop = 0.5, exclude_gsm = character(0)) {
  counts_file <- file.path(work_dir, "counts", paste0("counts_", label, ".txt"))
  runs_file   <- file.path(work_dir, "runs_control.tsv")
  if (!file.exists(counts_file)) { cat("    !!! Brak ", counts_file, "\n"); return(NULL) }

  raw <- read.table(counts_file, header = TRUE, sep = "\t", comment.char = "#",
                    stringsAsFactors = FALSE, check.names = FALSE)
  count_cols <- grep("\\.bam$", colnames(raw), value = TRUE)
  counts <- as.matrix(raw[, count_cols, drop = FALSE])
  rownames(counts) <- raw$Geneid
  colnames(counts) <- sub("\\.bam$", "", basename(colnames(counts)))

  # SRR → GSM; kilka runów jednej próbki = replikaty techniczne → suma
  runs <- read.delim(runs_file, stringsAsFactors = FALSE)
  gsm  <- runs$GSM[match(colnames(counts), runs$Run)]
  if (anyNA(gsm)) stop("Runy bez przypisanego GSM: ",
                       paste(colnames(counts)[is.na(gsm)], collapse = ", "))
  counts <- t(rowsum(t(counts), group = gsm))
  cat(paste0("    -> ", nrow(counts), " genów × ", ncol(counts), " próbek (GSM)\n"))
  if (length(exclude_gsm)) {                   # wykluczenia z uzasadnieniem z QC (etap 1)
    counts <- counts[, setdiff(colnames(counts), exclude_gsm), drop = FALSE]
    cat(paste0("    -> Wykluczone po QC: ", paste(exclude_gsm, collapse = ", "),
               " → zostaje ", ncol(counts), " próbek\n"))
  }

  # featureCounts summary (do QC)
  fc_sum <- tryCatch(suppressWarnings(read.delim(paste0(counts_file, ".summary"), check.names = FALSE)),
                     error = function(e) NULL)

  lib <- colSums(counts)
  cpm <- edgeR::cpm(counts)                    # CPM (edgeR), bez normalizacji TMM
  min_samples <- ceiling(min_prop * ncol(counts))
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  cat(paste0("    -> Filtr CPM ≥ ", min_cpm, " w ≥ ", min_samples, " próbkach: ",
             sum(keep), " / ", nrow(counts), "\n"))
  log2cpm <- log2(cpm[keep, , drop = FALSE] + 1)

  ids <- sub("\\.[0-9]+$", "", rownames(log2cpm))
  if (mean(grepl("^ENSG", ids)) > 0.5) {
    sym <- mapIds(org.Hs.eg.db, keys = ids, column = "SYMBOL",
                  keytype = "ENSEMBL", multiVals = "first")
    sym <- as.character(sym[ids])
  } else {
    sym <- ids                                  # GTF z symbolami (np. UCSC refGene)
  }
  res <- data.frame(PROBEID = rownames(log2cpm), SYMBOL = sym, log2cpm,
                    check.names = FALSE, stringsAsFactors = FALSE)
  res <- res[!is.na(res$SYMBOL) & res$SYMBOL != "" & res$SYMBOL != "NA", ]
  final_df <- deduplicate_by_brightness(res)

  qc_store(arm, pre = log2(counts + 1), post = as.matrix(final_df[, -1]),
           type = "rnaseq",
           extra = list(lib_sizes = lib, fc_summary = fc_sum,
                        strandedness = tryCatch(suppressWarnings(readLines(file.path(work_dir, "counts",
                                                                    "strandedness.txt"))),
                                                error = function(e) NA)))
  write_arm(final_df, out_file, prelog_file, "CPM (pre log2(CPM+1))", ncol(final_df) - 1)
}

process_arm11_gse116428 <- function() {
  cat("\n--- ARM11: GSE116428 (RNA-seq, HUVEC P0, 16 kontroli, 1 wykluczona po QC) ---\n")
  tryCatch(
    process_rnaseq_endo(file.path(base_endo, "GSE116428"),
                        "arm11", "ARM11_GSE116428",
                        "processed_data/exp_rnaseq_ARM11_GSE116428.csv",
                        "ctrl_ARM11_GSE116428.csv",
                        # GSM3231495 (SRR7451448): odstaje w QC (korelacja 0,76 vs ~0,91; RLE przesunięte
                        # i 3× szersze) oraz technicznie: 20,3% odczytów w genach (pozostałe 36,5–55,5%),
                        # 26,7% poza genami — sugeruje zanieczyszczenie DNA lub niedojrzały/zdegradowany RNA
                        exclude_gsm = "GSM3231495"),
    error = function(e) cat(paste0("    !!! BŁĄD ARM11: ", e$message, "\n")))
}

process_arm13_gse219078 <- function() {
  cat("\n--- ARM13: GSE219078 (RNA-seq, HDMEC, kontrole) ---\n")
  tryCatch(
    process_rnaseq_endo(file.path(base_endo, "GSE219078"),
                        "arm13", "ARM13_GSE219078",
                        "processed_data/exp_rnaseq_ARM13_GSE219078.csv",
                        "ctrl_ARM13_GSE219078.csv"),
    error = function(e) cat(paste0("    !!! BŁĄD ARM13: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# Affymetrix HG-U133A — wspólna funkcja dla ARM12 i ARM14
#
# oligo::read.celfiles (pd.hg.u133a; CEL) albo, dla E-MEXP-455, tabele punktów
# ArrayExpress (X, Y, intensywność) przebudowane do macierzy 712x712
#   → oligo::rma → hgu133a.db → najjaśniejszy probset per gen
# RMA wykonywane osobno dla każdego zbioru (jak w ARM1/ARM6).
# Dodatkowo: wykres degradacji RNA (AffyRNAdeg) — ważny przy dwukrotnej
# amplifikacji (Small Sample Assay) w obu zbiorach ex vivo.
# ════════════════════════════════════════════════════════════════
# ── E-MEXP-455: tabele ArrayExpress (konwersja z MAGE-ML), nie pliki CEL ──
# Kolumny danych: X, Y, intensywność, SD, piksele, outlier, maska (punkty macierzy,
# czyli te same dane surowe co w CEL, ale bez nagłówka skanera).
# HG-U133A: siatka 712 x 712, indeks punktu jak w CEL: fid = x + y*712 + 1.
is_ae_celtable <- function(f) {
  h <- tryCatch(readLines(f, n = 1, warn = FALSE), error = function(e) "")
  length(h) == 1 && grepl("CELIntensity", h)
}
read_ae_celtable <- function(f, ncol_grid = 712L) {
  # Wiersze mają różną liczbę pól: komórki z adnotacją sondy zaczynają się od
  # identyfikatora i metaColumn/metaRow/column/row, pozostałe od pustych pól.
  # Stałe jest tylko 7 OSTATNICH pól: X, Y, intensywność, SD, piksele, outlier, maska.
  L  <- readLines(f, warn = FALSE)[-1]
  L  <- L[nzchar(L)]
  sp <- strsplit(L, "\t", fixed = TRUE)
  n  <- lengths(sp)
  if (any(n < 7)) stop("wiersze z < 7 polami w ", basename(f))
  pick <- function(off) vapply(seq_along(sp), function(i) sp[[i]][n[i] - off], "")
  X <- as.integer(pick(6)); Y <- as.integer(pick(5)); I <- as.numeric(pick(4))
  if (anyNA(X) || anyNA(Y) || anyNA(I)) stop("nieczytelne X/Y/intensywność w ", basename(f))
  if (max(X) >= ncol_grid || max(Y) >= ncol_grid)
    stop("współrzędne poza siatką ", ncol_grid, "x", ncol_grid, " (max X = ", max(X), ", max Y = ", max(Y), ") w ", basename(f))
  v <- rep(NA_real_, ncol_grid * ncol_grid)
  v[X + Y * ncol_grid + 1L] <- I
  if (anyNA(v)) stop("brak ", sum(is.na(v)), " punktów macierzy w ", basename(f))
  v
}
build_efs_from_ae <- function(files, sample_names, pkg = "pd.hg.u133a") {
  m <- vapply(files, read_ae_celtable, numeric(712 * 712))
  colnames(m) <- sample_names
  pdat <- Biobase::AnnotatedDataFrame(data.frame(row.names = sample_names, index = seq_along(sample_names)))
  methods::new("ExpressionFeatureSet", assayData = Biobase::assayDataNew(exprs = m),
               phenoData = pdat, annotation = pkg)
}

process_affy_u133a <- function(files, sample_names, arm, out_file, prelog_file) {
  for (p in c("oligo", "pd.hg.u133a", "hgu133a.db")) {
    if (!requireNamespace(p, quietly = TRUE))
      stop("Brak pakietu ", p, " — BiocManager::install('", p, "')")
  }
  if (all(vapply(files, is_ae_celtable, logical(1)))) {
    cat("    -> format: tabele punktów ArrayExpress (MAGE-ML) — odtwarzam macierz 712x712\n")
    raw <- build_efs_from_ae(files, sample_names)
  } else {
    raw <- oligo::read.celfiles(files, pkgname = "pd.hg.u133a", verbose = FALSE)
    Biobase::sampleNames(raw) <- sample_names
  }
  cat(paste0("    -> pakiet platformy: ", raw@annotation, ", macierzy: ", length(sample_names), "\n"))

  pre <- log2(oligo::pm(raw))
  colnames(pre) <- sample_names

  # degradacja RNA 5'→3' (affy::AffyRNAdeg) — dodatkowa kontrola przy dwukrotnej amplifikacji
  slopes <- tryCatch({
    if (!requireNamespace("affy", quietly = TRUE) || !requireNamespace("hgu133acdf", quietly = TRUE))
      stop("brak affy/hgu133acdf")
    ab  <- affy::ReadAffy(filenames = files, sampleNames = sample_names)
    deg <- affy::AffyRNAdeg(ab)
    pdf(file.path("QC_output", paste0("RNAdeg_", arm, ".pdf")), width = 7, height = 6)
    affy::plotAffyRNAdeg(deg, cols = seq_along(sample_names))
    legend("topleft", legend = sample_names, col = seq_along(sample_names), lty = 1, cex = 0.8)
    dev.off()
    setNames(deg$slope, sample_names)
  }, error = function(e) { cat("    -> AffyRNAdeg pominięty (", e$message, ")\n"); NULL })
  if (!is.null(slopes)) { cat("    -> Nachylenie degradacji RNA:\n"); print(round(slopes, 3)) }

  es <- oligo::rma(raw)                       # tło + kwantyle + median polish
  m  <- Biobase::exprs(es)
  colnames(m) <- sample_names
  m  <- m[!grepl("^AFFX", rownames(m)), , drop = FALSE]

  sym <- AnnotationDbi::mapIds(hgu133a.db::hgu133a.db, keys = rownames(m),
                               column = "SYMBOL", keytype = "PROBEID", multiVals = "first")
  res <- data.frame(PROBEID = rownames(m), SYMBOL = as.character(sym[rownames(m)]), m,
                    check.names = FALSE, stringsAsFactors = FALSE)
  res <- res[!is.na(res$SYMBOL), ]
  final_df <- deduplicate_by_brightness(res)

  cat("    -> Korelacja Pearsona próbek (log2 RMA, geny):\n")
  print(round(cor(as.matrix(final_df[, -1])), 3))

  qc_store(arm, pre = pre, post = as.matrix(final_df[, -1]), type = "affy",
           extra = list(rna_deg_slope = slopes))
  write_arm(final_df, out_file, prelog_file, "RMA linear intensities (2^RMA)",
            ncol(final_df) - 1)
}

process_arm12_emexp455 <- function() {
  cat("\n--- ARM12: E-MEXP-455 (HG-U133A, HDMEC: dermalne BEC ex vivo) ---\n")
  d <- file.path(base_endo, "E-MEXP-455")
  map <- c("E-MEXP-455-raw-data-665374640.txt" = "ID0018_BEC",
           "E-MEXP-455-raw-data-665374679.txt" = "ID0021_BEC",
           "E-MEXP-455-raw-data-665374741.txt" = "ID0027_BEC",
           "E-MEXP-455-raw-data-665374809.txt" = "ID0029_BEC")
  files <- file.path(d, names(map))
  if (!all(file.exists(files))) {
    cat("    !!! Brak plików: ", paste(basename(files[!file.exists(files)]), collapse = ", "), "\n")
    return(NULL)
  }
  tryCatch(
    process_affy_u133a(files, unname(map), "ARM12_E-MEXP-455",
                       "processed_data/exp_affy_ARM12_E-MEXP-455.csv",
                       "ctrl_ARM12_E-MEXP-455.csv"),
    error = function(e) cat(paste0("    !!! BŁĄD ARM12: ", e$message, "\n")))
}

process_arm14_emexp167 <- function() {
  cat("\n--- ARM14: E-MEXP-167 (HG-U133A, HMVEC tkanki tłuszczowej: CD31+) ---\n")
  d <- file.path(base_endo, "E-MEXP-167")
  map <- c("BrinchmannD13NC31+.CEL" = "D13_CD31pos",
           "BrinchmannD15NC31+.CEL" = "D15_CD31pos",
           "BrinchmannD17CD31+.CEL" = "D17_CD31pos")
  files <- file.path(d, names(map))
  if (!all(file.exists(files))) {
    cat("    !!! Brak plików: ", paste(basename(files[!file.exists(files)]), collapse = ", "), "\n")
    return(NULL)
  }
  tryCatch(
    process_affy_u133a(files, unname(map), "ARM14_E-MEXP-167",
                       "processed_data/exp_affy_ARM14_E-MEXP-167.csv",
                       "ctrl_ARM14_E-MEXP-167.csv"),
    error = function(e) cat(paste0("    !!! BŁĄD ARM14: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# URUCHOMIENIE
# ════════════════════════════════════════════════════════════════
if (sys.nframe() == 0) {
  process_arm10_gse87295()
  process_arm11_gse116428()
  process_arm12_emexp455()
  process_arm13_gse219078()
  process_arm14_emexp167()
  cat("\n--- KONIEC: ARM10–ARM14 (śródbłonek) ---\n")
}
