# ============================================================
# main.R
#
# Przetwarzanie danych ekspresji mikromacierzowej HPMC — wszystkie ARM-y
#
# ARM1 — Affymetrix PrimeView U219     E-MTAB-7485   n_bio=5  waga=√5
# ARM2 — Agilent 072363 jednokanałowy  E-MTAB-6351   n_bio=2  waga=√2
# ARM3 — Illumina HumanRef-8 v2.0      GSE121372     n_bio=2  waga=√2
# ARM4 — Agilent 012391 dwukanałowy    GSE92454      n_bio=2  waga=√2
# ARM5 — Agilent 014850 dwukanałowy    GSE92453      n_bio=1  waga=√1
# ARM6 — Affymetrix PrimeView U219     E-MTAB-7793   n_bio=5  waga=√5
# ARM7 — Illumina HiSeq 2500 RNA-seq   GSE146955     n_bio=4  waga=√4
#
# Output: processed_data/exp_*.csv  (SYMBOL + kolumny próbek)
# ============================================================

Sys.setenv(OPENBLAS_NUM_THREADS = "1")
Sys.setenv(OMP_NUM_THREADS = "1")
Sys.setenv(MKL_NUM_THREADS = "1")

options(preprocessCore.n_threads = 1)

library(oligo)
library(limma)
library(affy)
library(AnnotationDbi)
library(biomaRt)
library(org.Hs.eg.db)
library(pd.hg.u219)
library(BiocParallel)
register(SerialParam())

base_raw <- "sequencing_and_array/DEG_HPMC_sequencing_and_array_data_raw"
dir.create("processed_data", showWarnings = FALSE)
dir.create("export_raw", showWarnings = FALSE)

# Zapisuje macierz ekspresji PRZED log2 do export_raw/
save_prelog2 <- function(mat, filename, note = "") {
  if (is.null(mat)) return(invisible(NULL))
  if (is.data.frame(mat) && "SYMBOL" %in% colnames(mat)) {
    df <- mat
  } else {
    df <- as.data.frame(mat, stringsAsFactors = FALSE)
    if (!is.null(rownames(mat)) && !all(rownames(mat) == as.character(seq_len(nrow(mat))))) {
      df <- cbind(SYMBOL = rownames(mat), df, stringsAsFactors = FALSE)
    }
  }

  path <- file.path("export_raw", filename)
  write.csv(df, path, row.names = FALSE)
  cat(paste0("    [prelog2] Zapisano: ", path,
             if (note != "") paste0("  (", note, ")") else "",
             "\n"))
  invisible(df)
}


safe_log2 <- function(mat) {
  mat[mat <= 0] <- NA
  return(log2(mat))
}


# Dwuetapowa unifikacja symboli genów:
#   1. alias2SymbolTable (limma/HGNC) — rozwiązuje aliasy i przestarzałe nazwy
#   2. SYMBOL → ENTREZID → SYMBOL (org.Hs.eg.db) — weryfikacja przez NCBI
unify_gene_symbols <- function(symbols) {
  unified <- limma::alias2SymbolTable(as.character(symbols))
  valid   <- !is.na(unified)
  result  <- unified

  if (any(valid)) {
    entrez <- mapIds(org.Hs.eg.db,
                     keys      = unified[valid],
                     column    = "ENTREZID",
                     keytype   = "SYMBOL",
                     multiVals = "first")
    official <- mapIds(org.Hs.eg.db,
                       keys      = as.character(entrez[!is.na(entrez)]),
                       column    = "SYMBOL",
                       keytype   = "ENTREZID",
                       multiVals = "first")
    official_for_valid <- official[as.character(entrez)]
    result[valid] <- ifelse(!is.na(official_for_valid),
                            official_for_valid,
                            unified[valid])
  }
  return(result)
}


get_mart <- function() {
  mirrors <- c(
    "https://www.ensembl.org",
    "https://useast.ensembl.org",
    "https://uswest.ensembl.org",
    "https://asia.ensembl.org"
  )
  for (m in mirrors) {
    mart <- tryCatch(
      biomaRt::useMart("ensembl",
                       dataset = "hsapiens_gene_ensembl",
                       host    = m),
      error = function(e) { cat(paste0("    -> Mirror down: ", m, "\n")); NULL }
    )

  if (!is.null(mart)) {
      cat(paste0("    -> Połączono z: ", m, "\n"))
      return(mart)
    }
  }
  cat("    !!! Wszystkie mirrory niedostępne\n")
  return(NULL)
}

# Wybór najjaśniejszej sondy per gen + unifikacja symboli
# Wspólny krok końcowy dla wszystkich platform po mapowaniu sond → symboli
deduplicate_by_brightness <- function(res) {
  res$SYMBOL <- unify_gene_symbols(res$SYMBOL)
  res        <- res[!is.na(res$SYMBOL), ]

  data_cols           <- setdiff(colnames(res), c("PROBEID", "CLEAN_ID", "SYMBOL"))
  res$ProbeBrightness <- rowMeans(res[, data_cols, drop = FALSE])
  res                 <- res[order(res$SYMBOL, -res$ProbeBrightness), ]
  final_res           <- res[!duplicated(res$SYMBOL), ]

  cat(paste0("    -> SUKCES! Zmapowano: ", nrow(final_res), " genów\n"))
  return(final_res[, c("SYMBOL", data_cols)])
}


# ════════════════════════════════════════════════════════════════
# ADNOTACJA — Agilent przez lokalne pliki GPL (GEO)
#
# Pliki GPL pobierane są automatycznie z GEO i zapisywane w
# annotation_cache/ — przy kolejnych uruchomieniach używany
# jest cache (brak potrzeby połączenia z internetem).
#
# Mapowanie platform:
#   ARM2 "072363" → GPL17077
#   ARM4 "012391" → GPL1708
#   ARM5 "014850" → GPL6480
# ════════════════════════════════════════════════════════════════

PLATFORM_TO_GPL <- list(
  "072363" = "GPL17077",
  "012391" = "GPL1708",
  "014850" = "GPL6480"
)

# Pobierz i sparsuj plik GPL z GEO
# Zwraca data.frame z kolumnami CLEAN_ID i SYMBOL
fetch_gpl <- function(gpl_id, cache_dir = "annotation_cache") {
  dir.create(cache_dir, showWarnings = FALSE)
  cache_file <- file.path(cache_dir, paste0(gpl_id, ".rds"))
  if (file.exists(cache_file)) {
    cat(paste0("    -> Cache: ", cache_file, "\n"))
    return(readRDS(cache_file))
  }
  nnn_prefix <- paste0(substr(gpl_id, 1, nchar(gpl_id) - 3), "nnn")
  url <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/platforms/",
                nnn_prefix, "/", gpl_id, "/soft/",
                gpl_id, "_family.soft.gz")
  tmp_file <- tempfile(fileext = ".soft.gz")
  cat(paste0("    -> Pobieram: ", url, "\n"))
  suppressWarnings(
    try(download.file(url, tmp_file, quiet = TRUE, mode = "wb"), silent = TRUE)
  )
  if (!file.exists(tmp_file) || file.size(tmp_file) < 10000) {
    cat("    !!! Plik zbyt mały lub nie istnieje\n")
    return(NULL)
  }
  cat(paste0("    -> Pobrano: ", round(file.size(tmp_file) / 1e6, 1), " MB\n"))
  cat("    -> Szukam tabeli platformy...\n")
  con <- gzcon(file(tmp_file, "rb"))
  table_lines <- character(0)
  in_table    <- FALSE
  tryCatch({
    while (TRUE) {
      line <- readLines(con, n = 1, warn = FALSE)
      if (length(line) == 0) break
      if (grepl("^!platform_table_begin", line, ignore.case = TRUE)) {
        in_table <- TRUE; next
      }
      if (grepl("^!platform_table_end", line, ignore.case = TRUE)) break
      if (in_table) table_lines <- c(table_lines, line)
    }
  }, error = function(e) {
    cat(paste0("    -> Przerwano czytanie: ", e$message, "\n"))
  })
  close(con)
  cat(paste0("    -> Wierszy tabeli: ", length(table_lines), "\n"))
  if (length(table_lines) < 2) {
    cat("    !!! Za mało danych w tabeli platformy\n")
    return(NULL)
  }
  df <- tryCatch(
    read.table(text = paste(table_lines, collapse = "\n"),
               header = TRUE, sep = "\t", fill = TRUE,
               quote = "", comment.char = "",
               stringsAsFactors = FALSE, check.names = FALSE),
    error = function(e) {
      cat(paste0("    !!! Błąd parsowania: ", e$message, "\n"))
      NULL
    }
  )
  if (is.null(df) || nrow(df) == 0) return(NULL)
  cat(paste0("    -> Kolumny GPL: ", paste(colnames(df), collapse = " | "), "\n"))

# ── Hardkodowane overrides dla znanych platform ──────────────
  known_id_cols <- list(
    "GPL1708"  = "SPOT_ID",   # Agilent G4112A: NAME=RefSeq, SPOT_ID=A_23_P*
    "GPL6480"  = "ID",
    "GPL17077" = "ID"
  )
  id_col <- if (!is.null(known_id_cols[[gpl_id]])) {
    cat(paste0("    -> Kolumna ID (override): '", known_id_cols[[gpl_id]], "'\n"))
    known_id_cols[[gpl_id]]
  } else {
    colnames(df)[1]
  }
  # ─────────────────────────────────────────────────────────────

  sym_col <- grep("gene_symbol|gene\\.symbol|genesymbol|symbol",
                  colnames(df), ignore.case = TRUE, value = TRUE)[1]
  if (is.na(sym_col)) {
    cat(paste0("    !!! Brak kolumny SYMBOL. Dostępne: ",
               paste(colnames(df), collapse = ", "), "\n"))
    return(NULL)
  }
  cat(paste0("    -> ID: '", id_col, "', SYMBOL: '", sym_col, "'\n"))
  ann <- data.frame(
    CLEAN_ID = as.character(df[[id_col]]),
    SYMBOL   = as.character(df[[sym_col]]),
    stringsAsFactors = FALSE
  )
  ann$SYMBOL <- trimws(gsub("///.*", "", ann$SYMBOL))
  ann <- ann[!is.na(ann$SYMBOL) & ann$SYMBOL != "" & ann$SYMBOL != "---", ]
  ann <- ann[!duplicated(ann$CLEAN_ID), ]
  cat(paste0("    -> Sond z symbolem: ", nrow(ann), "\n"))
  saveRDS(ann, cache_file)
  cat(paste0("    -> Cache zapisany: ", cache_file, "\n"))
  return(ann)
}


annotate_agilent <- function(mat, platform_id = "014850") {
  raw_probes   <- rownames(mat)
  clean_probes <- gsub("\\.[0-9]+$", "", raw_probes)

  cat(paste0("\n    -> Adnotacja: ", nrow(mat),
             " sond, platforma Agilent-", platform_id, "\n"))

  # ── 1. Pobierz GPL (z cache lub z GEO) ──────────────────────
  gpl_id <- PLATFORM_TO_GPL[[platform_id]]
  ann    <- NULL

  if (!is.null(gpl_id)) {
    ann <- fetch_gpl(gpl_id)
  }

  # ── 2. Fallback: biomaRt (jak poprzednio) ───────────────────
  if (is.null(ann) || nrow(ann) == 0) {
    cat("    -> GPL niedostępne — próbuję biomaRt...\n")
    # [tu wklej oryginalną logikę biomaRt jeśli chcesz mieć backup]
  }

  # ── 3. Ostatni fallback: surowe dane ────────────────────────
  if (is.null(ann) || nrow(ann) == 0) {
    cat("    !!! Brak adnotacji — zwracam surowe dane\n")
    return(data.frame(SYMBOL = raw_probes, mat, check.names = FALSE))
  }

  # ── 4. Merge sond z macierzą ────────────────────────────────
  temp_map <- data.frame(
    PROBEID  = raw_probes,
    CLEAN_ID = clean_probes,
    stringsAsFactors = FALSE
  )
  ann_merged <- merge(temp_map, ann, by = "CLEAN_ID")
  ann_merged <- ann_merged[!is.na(ann_merged$SYMBOL) &
                             ann_merged$SYMBOL != "", ]

  mat_df         <- as.data.frame(mat)
  mat_df$PROBEID <- rownames(mat_df)
  res            <- merge(ann_merged, mat_df, by = "PROBEID")

  return(deduplicate_by_brightness(res))
}


# ════════════════════════════════════════════════════════════════
# NORMALIZACJA — Agilent dwukanałowy (ARM4, ARM5)
#
# Pipeline: read.maimages → normexp → LOESS within → quantile between → RG.MA
# Wszystkie pliki przetwarzane razem (wsadowo) — wymagane dla normalizacji
# między tablicami. Zwraca listę: nazwa_pliku → list(Cy3, Cy5).
# ════════════════════════════════════════════════════════════════


read_agilent_batch <- function(filepaths) {
  raw <- read.maimages(
    filepaths,
    source  = "agilent",
    columns = list(G = "gMedianSignal", R = "rMedianSignal"),
    names   = gsub("\\.txt\\.gz|\\.txt", "", basename(filepaths))
  )
  probes <- raw$genes$ProbeName

  # Korekcja tła per kanał osobno
  bg <- backgroundCorrect(raw, method = "normexp")

  cat("  Pierwsze 3 nazwy kolumn raw$G:", paste(head(colnames(raw$G), 3), collapse=", "), "\n")
  cat("  VIM w G[1] (powinno być Cy3):", raw$G[raw$genes$ProbeName == "A_23_P161194", 1], "\n")
  cat("  VIM w R[1] (powinno być Cy5):", raw$R[raw$genes$ProbeName == "A_23_P161194", 1], "\n")
  cat("  VIM w G[2] (powinno być Cy5/ctrl):", raw$G[raw$genes$ProbeName == "A_23_P161194", 2], "\n")
  cat("  VIM w R[2] (powinno być Cy3/exp):", raw$R[raw$genes$ProbeName == "A_23_P161194", 2], "\n")


# ================================================
# Filtr: sonda musi mieć sygnał > 10 w obu kanałach w co najmniej 1 arrayu
  expressed <- rowSums(bg$G > 10) >= 1 | rowSums(bg$R > 10) >= 1

#   POMYSŁ INNEGO FILTRA:
# expressed <- rowSums(bg$G > 10) >= ceiling(ncol(bg$G) * 0.5) |
#              rowSums(bg$R > 10) >= ceiling(ncol(bg$R) * 0.5)

  cat(paste0(" Sond po filtrze: ", sum(expressed), " / ", nrow(bg$G), "\n"))
  bg$G <- bg$G[expressed, ]
  bg$R <- bg$R[expressed, ]
  probes <- probes[expressed]
# ================================================

  # Normalizuj Cy3 i Cy5 OSOBNO (quantile między arrayami, per kanał)
  G_norm <- normalizeBetweenArrays(bg$G, method = "quantile")
  R_norm <- normalizeBetweenArrays(bg$R, method = "quantile")

  n_arrays <- ncol(G_norm)
  result   <- vector("list", n_arrays)
  for (i in seq_len(n_arrays)) {
    arr_name    <- colnames(G_norm)[i]
    result[[i]] <- list(
      Cy3 = setNames(G_norm[, i], probes),
      Cy5 = setNames(R_norm[, i], probes)
    )
    names(result)[i] <- arr_name
  }
  cat(paste0("    -> Znormalizowano (normexp + quantile per kanał): ",
             n_arrays, " arrayów\n"))

#   G_median <- median(G_norm, na.rm = TRUE)
#   R_median <- median(R_norm, na.rm = TRUE)
#   R_norm   <- R_norm * (G_median / R_median)

  return(result)
}


# ════════════════════════════════════════════════════════════════
# WALIDACJA NORMALIZACJI — porównanie quantile per kanał vs loess within
# ════════════════════════════════════════════════════════════════
validate_normalization_method <- function(files, arm_name = "ARM4") {

  cat(paste0("\n--- WALIDACJA normalizacji: ", arm_name, " ---\n"))
  dir.create("validation_ARM4_ARM5_channel_quantile", showWarnings = FALSE)

  probes <- read.maimages(
    files[1], source = "agilent",
    columns = list(G = "gProcessedSignal", R = "rProcessedSignal")
  )$genes$ProbeName

  # ── Metoda 1: wasza (quantile per kanał) ─────────────────────
  cat("  -> Metoda 1: normexp + quantile per kanał...\n")
  raw1 <- read.maimages(
    files, source = "agilent",
    columns = list(G = "gProcessedSignal", R = "rProcessedSignal"),
    names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files))
  )

  bg1    <- backgroundCorrect(raw1, method = "normexp")

# =========================================================================================

  # ── Diagnostyka normexp (przed i po) ─────────────────────────
  pdf(paste0("validation_ARM4_ARM5_channel_quantile/normexp_diagnostic_", arm_name, ".pdf"),
      width = 10, height = 5)

  for (i in seq_len(ncol(raw1$G))) {
    par(mfrow = c(1, 2))

    # Przed normexp
    vals_before <- c(raw1$G[, i], raw1$R[, i])
    hist(vals_before, breaks = 100,
         main   = paste0("Before normexp\n", colnames(raw1$G)[i]),
         xlab   = "Intensity",
         col    = "lightcoral",
         border = NA)
    abline(v = 0, col = "red", lwd = 2, lty = 2)

    # Po normexp
    vals_after <- c(bg1$G[, i], bg1$R[, i])
    hist(vals_after, breaks = 100,
         main   = paste0("After normexp\n", colnames(bg1$G)[i]),
         xlab   = "Intensity",
         col    = "lightblue",
         border = NA)
    abline(v = 0, col = "red", lwd = 2, lty = 2)
  }

  dev.off()
  cat(paste0("  -> Diagnostyka normexp: validation_ARM4_ARM5_channel_quantile/normexp_diagnostic_",
             arm_name, ".pdf\n"))

  # Liczby diagnostyczne
  cat("  -> PRZED normexp:\n")
  cat(paste0("     Min G: ", round(min(raw1$G, na.rm = TRUE), 4),
             "  Min R: ", round(min(raw1$R, na.rm = TRUE), 4), "\n"))
  cat(paste0("     Wartości <= 0 (G+R): ",
             sum(raw1$G <= 0, na.rm = TRUE) + sum(raw1$R <= 0, na.rm = TRUE), "\n"))
  cat("  -> PO normexp:\n")
  cat(paste0("     Min G: ", round(min(bg1$G, na.rm = TRUE), 4),
             "  Min R: ", round(min(bg1$R, na.rm = TRUE), 4), "\n"))
  cat(paste0("     Wartości <= 0 (G+R): ",
             sum(bg1$G <= 0, na.rm = TRUE) + sum(bg1$R <= 0, na.rm = TRUE), "\n"))

# =========================================================================================

  G_q    <- normalizeBetweenArrays(bg1$G, method = "quantile")
  R_q    <- normalizeBetweenArrays(bg1$R, method = "quantile")

# ====================

  # ── Diagnostyka quantile normalizacji ────────────────────────
  pdf(paste0("validation_ARM4_ARM5_channel_quantile/quantile_diagnostic_", arm_name, ".pdf"),
      width = 10, height = 5)
  par(mfrow = c(1, 2))

  boxplot(log2(bg1$G), main = "Before quantile (Cy3)",
          las = 2, cex.axis = 0.5, col = "lightcoral",
          ylab = "log2 intensity")

  boxplot(log2(G_q), main = "After quantile (Cy3)",
          las = 2, cex.axis = 0.5, col = "lightblue",
          ylab = "log2 intensity")

  dev.off()
  cat(paste0("  -> Diagnostyka quantile: validation_ARM4_ARM5_channel_quantile/quantile_diagnostic_",
             arm_name, ".pdf\n"))
# ====================

  # dye-swap average dla pierwszego pacjenta (ctrl_A: Cy3[1] + Cy5[2])
  ctrl_quantile <- rowMeans(cbind(G_q[, 1], R_q[, 2]))

# ── Metoda 2: loess within + quantile between (Smyth & Altman 2013) ──
  cat("  -> Metoda 2: normexp + loess within (M) + quantile between (A)...\n")
  raw2 <- read.maimages(
    files, source = "agilent",
    columns = list(G = "gProcessedSignal", R = "rProcessedSignal"),
    names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files))
  )
  bg2    <- backgroundCorrect(raw2, method = "normexp")
  ma2    <- normalizeWithinArrays(bg2, method = "loess")
  A_norm <- normalizeBetweenArrays(ma2$A, method = "quantile")
  # M zostaje z loessa, A znormalizowane quantile
  # Odtworzenie kanałów: log2(G) = A - M/2,  log2(R) = A + M/2
  G_loess <- 2^(A_norm - ma2$M / 2)
  R_loess <- 2^(A_norm + ma2$M / 2)
  ctrl_loess <- rowMeans(cbind(G_loess[, 1], R_loess[, 2]))

  # ── Porównanie ────────────────────────────────────────────────
  log_q <- log2(ctrl_quantile)
  log_l <- log2(ctrl_loess)

  r_pearson  <- cor(log_q, log_l, method = "pearson")
  r_spearman <- cor(log_q, log_l, method = "spearman")
  diff       <- log_q - log_l

  cat(paste0("\n  WYNIKI WALIDACJI (", arm_name, "):\n"))
  cat(paste0("  Korelacja Pearsona:   r = ", round(r_pearson,  6), "\n"))
  cat(paste0("  Korelacja Spearmana:  r = ", round(r_spearman, 6), "\n"))
  cat(paste0("  Średnia różnica:      ",     round(mean(diff), 6), " log2\n"))
  cat(paste0("  SD różnicy:           ",     round(sd(diff),   6), " log2\n"))
  cat(paste0("  Max |różnica|:        ",     round(max(abs(diff)), 6), " log2\n"))

  # ── Wykresy ───────────────────────────────────────────────────
  pdf(paste0("validation_ARM4_ARM5_channel_quantile/normalization_validation_", arm_name, ".pdf"),
      width = 12, height = 5)
  par(mfrow = c(1, 3))

# 1. Scatter
  plot(log_q, log_l, pch = ".", cex = 0.5,
       main = paste0("Scatter: quantile vs loess\nr = ", round(r_pearson, 5)),
       xlab = "log2 intensity (quantile per channel)",
       ylab = "log2 intensity (loess within + quantile between)")
  abline(0, 1, col = "red", lwd = 2)

  # 2. Bland-Altman
  mean_ab <- (log_q + log_l) / 2
  plot(mean_ab, diff, pch = ".", cex = 0.5,
       main = "Bland-Altman plot",
       xlab = "Mean log2 (both methods)",
       ylab = "Difference (quantile - loess)")
  abline(h = 0,                              col = "red",  lwd = 2)
  abline(h = mean(diff) + 1.96 * sd(diff),  col = "blue", lwd = 1, lty = 2)
  abline(h = mean(diff) - 1.96 * sd(diff),  col = "blue", lwd = 1, lty = 2)
  legend("topright",
         legend = c("zero", "mean +/- 1.96 SD"),
         col    = c("red", "blue"), lty = c(1, 2), cex = 0.8)

  # 3. Boxplot
  boxplot(list(quantile = log_q, loess = log_l),
          main = "log2 intensity distribution",
          ylab = "log2 intensity",
          col  = c("lightblue", "lightyellow"))

  dev.off()

  cat(paste0("  -> Wykresy zapisane: validation_ARM4_ARM5_channel_quantile/normalization_validation_",
             arm_name, ".pdf\n"))

  # ── Zapis liczbowy ────────────────────────────────────────────
  results <- data.frame(
    arm          = arm_name,
    r_pearson    = r_pearson,
    r_spearman   = r_spearman,
    mean_diff    = mean(diff),
    sd_diff      = sd(diff),
    max_abs_diff = max(abs(diff))
  )
  write.csv(results,
            paste0("validation_ARM4_ARM5_channel_quantile/normalization_validation_", arm_name, ".csv"),
            row.names = FALSE)

  invisible(results)
}

# ════════════════════════════════════════════════════════════════
# WALIDACJA: czy quantile normalizacja zachowuje różnice biologiczne?
# Tylko ARM4 — bo mamy 2 biologicznie różnych pacjentów (ctrl_A, ctrl_C)
# ════════════════════════════════════════════════════════════════
validate_quantile_preserves_biology <- function(files_arm4, files_arm5, files_arm2) {

  cat("\n--- WALIDACJA: zachowanie różnic biologicznych po quantile ---\n")
  dir.create("validation_ARM4_ARM5_channel_quantile", showWarnings = FALSE)

  # ════════════════════════════════════════════════════════════
  # ARM4: ctrl_A vs ctrl_C (dwukanałowy)
  # ════════════════════════════════════════════════════════════
  cat("\n  >> ARM4: ctrl_A vs ctrl_C\n")
  raw4 <- read.maimages(
    files_arm4, source = "agilent",
    columns = list(G = "gProcessedSignal", R = "rProcessedSignal"),
    names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files_arm4))
  )
  bg4 <- backgroundCorrect(raw4, method = "normexp")

  ctrl_A_pre <- rowMeans(cbind(bg4$G[, 1], bg4$R[, 2]))
  ctrl_C_pre <- rowMeans(cbind(bg4$G[, 3], bg4$R[, 4]))

  G_q4 <- normalizeBetweenArrays(bg4$G, method = "quantile")
  R_q4 <- normalizeBetweenArrays(bg4$R, method = "quantile")

  ctrl_A_post <- rowMeans(cbind(G_q4[, 1], R_q4[, 2]))
  ctrl_C_post <- rowMeans(cbind(G_q4[, 3], R_q4[, 4]))

  cor4_pre  <- cor(log2(ctrl_A_pre),  log2(ctrl_C_pre),  method = "pearson")
  cor4_post <- cor(log2(ctrl_A_post), log2(ctrl_C_post), method = "pearson")
  diff4_pre  <- log2(ctrl_A_pre)  - log2(ctrl_C_pre)
  diff4_post <- log2(ctrl_A_post) - log2(ctrl_C_post)

  cat(paste0("    Pearson przed quantile: r = ", round(cor4_pre,  6), "\n"))
  cat(paste0("    Pearson po quantile:    r = ", round(cor4_post, 6), "\n"))
  cat(paste0("    SD diff przed: ", round(sd(diff4_pre,  na.rm=TRUE), 6), "\n"))
  cat(paste0("    SD diff po:    ", round(sd(diff4_post, na.rm=TRUE), 6), "\n"))

  # ════════════════════════════════════════════════════════════
  # ARM5: porównanie dwóch losowych pacjentów HLP (dwukanałowy)
  # ════════════════════════════════════════════════════════════
  cat("\n  >> ARM5: HLP1 vs HLP2 (przykladowa para)\n")
  raw5 <- read.maimages(
    files_arm5, source = "agilent",
    columns = list(G = "gProcessedSignal", R = "rProcessedSignal"),
    names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files_arm5))
  )
  bg5 <- backgroundCorrect(raw5, method = "normexp")

  arr5 <- colnames(bg5$G)
  hlp1_3 <- arr5[grepl("HLP1(?![0-9]).*_3-Control_5", arr5, perl=TRUE)]
  hlp1_5 <- arr5[grepl("HLP1(?![0-9]).*_5-Control_3", arr5, perl=TRUE)]
  hlp2_3 <- arr5[grepl("HLP2(?![0-9]).*_3-Control_5", arr5, perl=TRUE)]
  hlp2_5 <- arr5[grepl("HLP2(?![0-9]).*_5-Control_3", arr5, perl=TRUE)]

  if (length(hlp1_3)==1 && length(hlp1_5)==1 &&
      length(hlp2_3)==1 && length(hlp2_5)==1) {

    hlp1_pre <- rowMeans(cbind(bg5$R[, hlp1_3], bg5$G[, hlp1_5]))
    hlp2_pre <- rowMeans(cbind(bg5$R[, hlp2_3], bg5$G[, hlp2_5]))

    G_q5 <- normalizeBetweenArrays(bg5$G, method = "quantile")
    R_q5 <- normalizeBetweenArrays(bg5$R, method = "quantile")

    hlp1_post <- rowMeans(cbind(R_q5[, hlp1_3], G_q5[, hlp1_5]))
    hlp2_post <- rowMeans(cbind(R_q5[, hlp2_3], G_q5[, hlp2_5]))

    cor5_pre  <- cor(log2(hlp1_pre),  log2(hlp2_pre),  method = "pearson")
    cor5_post <- cor(log2(hlp1_post), log2(hlp2_post), method = "pearson")
    diff5_pre  <- log2(hlp1_pre)  - log2(hlp2_pre)
    diff5_post <- log2(hlp1_post) - log2(hlp2_post)

    cat(paste0("    Pearson przed quantile: r = ", round(cor5_pre,  6), "\n"))
    cat(paste0("    Pearson po quantile:    r = ", round(cor5_post, 6), "\n"))
    cat(paste0("    SD diff przed: ", round(sd(diff5_pre,  na.rm=TRUE), 6), "\n"))
    cat(paste0("    SD diff po:    ", round(sd(diff5_post, na.rm=TRUE), 6), "\n"))
  } else {
    cat("    !!! Nie znaleziono par HLP1/HLP2\n")
    hlp1_pre <- hlp2_pre <- hlp1_post <- hlp2_post <- NULL
    cor5_pre <- cor5_post <- diff5_pre <- diff5_post <- NA
  }

  # ════════════════════════════════════════════════════════════
  # ARM2: NM vs NMS (jednokanałowy)
  # ════════════════════════════════════════════════════════════
  cat("\n  >> ARM2: NM vs NMS\n")
  raw2 <- read.maimages(
    files_arm2, source = "agilent", green.only = TRUE, names = NULL
  )
  bg2  <- backgroundCorrect(raw2, method = "normexp")
  mat2 <- bg2$E
  colnames(mat2) <- gsub("\\.txt$", "", basename(files_arm2), ignore.case=TRUE)

  cols_NM  <- grep("^NM[ABC]($|_)",  colnames(mat2), value=TRUE)
  cols_NMS <- grep("^NMS[AB]($|_)", colnames(mat2), value=TRUE)

  NM_pre  <- rowMeans(mat2[, cols_NM,  drop=FALSE])
  NMS_pre <- rowMeans(mat2[, cols_NMS, drop=FALSE])

  mat2_q  <- normalizeBetweenArrays(bg2$E, method = "quantile")
  colnames(mat2_q) <- colnames(mat2)

  NM_post  <- rowMeans(mat2_q[, cols_NM,  drop=FALSE])
  NMS_post <- rowMeans(mat2_q[, cols_NMS, drop=FALSE])

  cor2_pre  <- cor(log2(NM_pre),  log2(NMS_pre),  method = "pearson")
  cor2_post <- cor(log2(NM_post), log2(NMS_post), method = "pearson")
  diff2_pre  <- log2(NM_pre)  - log2(NMS_pre)
  diff2_post <- log2(NM_post) - log2(NMS_post)

  cat(paste0("    Pearson przed quantile: r = ", round(cor2_pre,  6), "\n"))
  cat(paste0("    Pearson po quantile:    r = ", round(cor2_post, 6), "\n"))
  cat(paste0("    SD diff przed: ", round(sd(diff2_pre,  na.rm=TRUE), 6), "\n"))
  cat(paste0("    SD diff po:    ", round(sd(diff2_post, na.rm=TRUE), 6), "\n"))

  # ════════════════════════════════════════════════════════════
  # Wykresy — 3 wiersze (ARM4, ARM5, ARM2) x 3 kolumny
  # ════════════════════════════════════════════════════════════
  pdf("validation_ARM4_ARM5_channel_quantile/biology_preserved_ALL.pdf",
      width = 12, height = 15)
  par(mfrow = c(3, 3))

  # ARM4
  plot(log2(ctrl_A_pre), log2(ctrl_C_pre), pch=".", cex=0.5, col="coral",
       main=paste0("ARM4 Before quantile\nr=",round(cor4_pre,4)),
       xlab="log2 ctrl_A", ylab="log2 ctrl_C")
  abline(0,1,col="red",lwd=2)

  plot(log2(ctrl_A_post), log2(ctrl_C_post), pch=".", cex=0.5, col="steelblue",
       main=paste0("ARM4 After quantile\nr=",round(cor4_post,4)),
       xlab="log2 ctrl_A", ylab="log2 ctrl_C")
  abline(0,1,col="red",lwd=2)

  boxplot(list("before"=diff4_pre, "after"=diff4_post),
          main="ARM4 ctrl_A - ctrl_C", ylab="log2 diff",
          col=c("coral","steelblue"))
  abline(h=0,col="red",lwd=2,lty=2)

  # ARM5
  if (!is.null(hlp1_pre)) {
    plot(log2(hlp1_pre), log2(hlp2_pre), pch=".", cex=0.5, col="coral",
         main=paste0("ARM5 Before quantile\nr=",round(cor5_pre,4)),
         xlab="log2 HLP1", ylab="log2 HLP2")
    abline(0,1,col="red",lwd=2)

    plot(log2(hlp1_post), log2(hlp2_post), pch=".", cex=0.5, col="steelblue",
         main=paste0("ARM5 After quantile\nr=",round(cor5_post,4)),
         xlab="log2 HLP1", ylab="log2 HLP2")
    abline(0,1,col="red",lwd=2)

    boxplot(list("before"=diff5_pre, "after"=diff5_post),
            main="ARM5 HLP1 - HLP2", ylab="log2 diff",
            col=c("coral","steelblue"))
    abline(h=0,col="red",lwd=2,lty=2)
  } else {
    plot.new(); plot.new(); plot.new()
  }

  # ARM2
  plot(log2(NM_pre), log2(NMS_pre), pch=".", cex=0.5, col="coral",
       main=paste0("ARM2 Before quantile\nr=",round(cor2_pre,4)),
       xlab="log2 NM", ylab="log2 NMS")
  abline(0,1,col="red",lwd=2)

  plot(log2(NM_post), log2(NMS_post), pch=".", cex=0.5, col="steelblue",
       main=paste0("ARM2 After quantile\nr=",round(cor2_post,4)),
       xlab="log2 NM", ylab="log2 NMS")
  abline(0,1,col="red",lwd=2)

  boxplot(list("before"=diff2_pre, "after"=diff2_post),
          main="ARM2 NM - NMS", ylab="log2 diff",
          col=c("coral","steelblue"))
  abline(h=0,col="red",lwd=2,lty=2)

  dev.off()
  cat("\n  -> Wykresy: validation_ARM4_ARM5_channel_quantile/biology_preserved_ALL.pdf\n")

  # ── Zapis liczbowy ────────────────────────────────────────
  results <- data.frame(
    arm            = c("ARM4",      "ARM5",      "ARM2"),
    cor_before     = c(cor4_pre,    cor5_pre,    cor2_pre),
    cor_after      = c(cor4_post,   cor5_post,   cor2_post),
    sd_diff_before = c(sd(diff4_pre,  na.rm=TRUE),
                       sd(diff5_pre,  na.rm=TRUE),
                       sd(diff2_pre,  na.rm=TRUE)),
    sd_diff_after  = c(sd(diff4_post, na.rm=TRUE),
                       sd(diff5_post, na.rm=TRUE),
                       sd(diff2_post, na.rm=TRUE))
  )
  write.csv(results,
            "validation_ARM4_ARM5_channel_quantile/biology_preserved_ALL.csv",
            row.names=FALSE)
  cat("  -> CSV: validation_ARM4_ARM5_channel_quantile/biology_preserved_ALL.csv\n")

  invisible(results)
}

# ════════════════════════════════════════════════════════════════
# BIMODALITY VALIDATION — per channel, per biological sample
# ════════════════════════════════════════════════════════════════
validate_expression_filter_perchannel <- function(files, arm_name,
                                                   threshold = 10,
                                                   out_dir = "validation_ARM4_ARM5_channel_quantile") {
  dir.create(out_dir, showWarnings = FALSE)
  cat(paste0("\n--- BIMODALITY (per channel): ", arm_name, " ---\n"))

  is_single_channel <- grepl("ARM2|6351|072363", arm_name)

  # ── 1. Read & background correct ────────────────────────────
  raw <- if (is_single_channel) {
    read.maimages(files, source = "agilent", green.only = TRUE,
                  columns = list(G = "gMedianSignal"),
                  names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files)))
  } else {
    read.maimages(files, source = "agilent",
                  columns = list(G = "gMedianSignal", R = "rMedianSignal"),
                  names   = gsub("\\.txt\\.gz|\\.txt", "", basename(files)))
  }
  bg <- backgroundCorrect(raw, method = "normexp")

  arr_names <- if (is_single_channel) colnames(bg$E) else colnames(bg$G)
  n_probes  <- if (is_single_channel) nrow(bg$E)     else nrow(bg$G)

  # ── 2. Build named list of signal vectors (one entry per curve) ──
  # Each entry: list(signal = numeric vector, label = string,
  #                  role = "ctrl"/"exp"/"single", arr = array name)
  curves <- list()

  if (is_single_channel) {
    # ARM2: each array is one curve
    for (arr in arr_names) {
      role <- if (grepl("^NMS", arr)) "exp" else "ctrl"
      curves[[paste0(arr, "_Cy3")]] <- list(
        signal = bg$E[, arr],
        label  = arr,
        role   = role,
        arr    = arr
      )
    }

  } else if (grepl("ARM4|92454", arm_name)) {
    # ARM4: hardcoded dye-swap scheme
    # GSM*913: ctrl_A=Cy3, exp_TEMA=Cy5
    # GSM*914: ctrl_A=Cy5, exp_TEMA=Cy3  (dye-swap)
    # GSM*915: ctrl_C=Cy3, exp_TEMC=Cy5
    # GSM*916: ctrl_C=Cy5, exp_TEMC=Cy3  (dye-swap)
    scheme <- list(
      list(idx=1, cy="G", label="ctrl_A (Cy3, arr1)", role="ctrl"),
      list(idx=1, cy="R", label="exp_TEMA (Cy5, arr1)", role="exp"),
      list(idx=2, cy="R", label="ctrl_A (Cy5, arr2)",  role="ctrl"),
      list(idx=2, cy="G", label="exp_TEMA (Cy3, arr2)", role="exp"),
      list(idx=3, cy="G", label="ctrl_C (Cy3, arr3)",  role="ctrl"),
      list(idx=3, cy="R", label="exp_TEMC (Cy5, arr3)", role="exp"),
      list(idx=4, cy="R", label="ctrl_C (Cy5, arr4)",  role="ctrl"),
      list(idx=4, cy="G", label="exp_TEMC (Cy3, arr4)", role="exp")
    )
    for (s in scheme) {
      mat   <- if (s$cy == "G") bg$G else bg$R
      key   <- gsub("[() ,]", "_", s$label)
      curves[[key]] <- list(signal = mat[, s$idx],
                            label  = s$label,
                            role   = s$role,
                            arr    = arr_names[s$idx])
    }

  } else {
    # ARM5: detect pool-vs-pool and HLP arrays from names
    for (arr in arr_names) {
      is_pool <- grepl("_C[0-9]+-[35]_C[0-9]+-[35]", arr) & !grepl("HLP", arr)

      if (is_pool) {
        # Both channels = control (pool vs pool)
        curves[[paste0(arr, "_Cy3")]] <- list(
          signal = bg$G[, arr],
          label  = paste0(arr, " Cy3 [pool]"),
          role   = "ctrl", arr = arr)
        curves[[paste0(arr, "_Cy5")]] <- list(
          signal = bg$R[, arr],
          label  = paste0(arr, " Cy5 [pool]"),
          role   = "ctrl", arr = arr)

      } else if (grepl("HLP", arr)) {
        # _3-Control_5 → sample=Cy3, ctrl=Cy5
        # _5-Control_3 → sample=Cy5, ctrl=Cy3
        hlp_id <- gsub(".*_(HLP[0-9]+)_.*", "\\1", arr)
        grp    <- if (grepl("NoEpi", arr)) "NoEpi" else
                  if (grepl("Epi",   arr)) "Epi"   else "HLP"

        if (grepl("_3-Control_5", arr)) {
          curves[[paste0(arr, "_Cy3_exp")]] <- list(
            signal = bg$G[, arr],
            label  = paste0(hlp_id, " Cy3 [", grp, " exp]"),
            role   = "exp", arr = arr)
          curves[[paste0(arr, "_Cy5_ctrl")]] <- list(
            signal = bg$R[, arr],
            label  = paste0(hlp_id, " Cy5 [pool ctrl]"),
            role   = "ctrl", arr = arr)
        } else if (grepl("_5-Control_3", arr)) {
          curves[[paste0(arr, "_Cy5_exp")]] <- list(
            signal = bg$R[, arr],
            label  = paste0(hlp_id, " Cy5 [", grp, " exp]"),
            role   = "exp", arr = arr)
          curves[[paste0(arr, "_Cy3_ctrl")]] <- list(
            signal = bg$G[, arr],
            label  = paste0(hlp_id, " Cy3 [pool ctrl]"),
            role   = "ctrl", arr = arr)
        }
      }
    }
  }

  n_curves <- length(curves)
  cat(paste0("    Curves to plot: ", n_curves, "\n"))

  # ── 3. Filter mask (probe expressed in ≥1 array) ─────────────
  if (is_single_channel) {
    expressed <- rowSums(bg$E > threshold) >= 1
  } else {
    expressed <- rowSums(bg$G > threshold) >= 1 |
                 rowSums(bg$R > threshold) >= 1
  }
  n_after <- sum(expressed)
  cat(paste0("    Probes before filter: ", n_probes,
             "  |  after: ", n_after,
             "  |  removed: ", n_probes - n_after, "\n"))

  # ── 4. Colors: ctrl=steelblue, exp=coral, single=gray ────────
  role_col <- c(ctrl = "steelblue", exp = "coral", single = "gray40")

# ── 5. Compute histogram — jeden kanał reprezentatywny ───────
  # Bierzemy pierwszy kanał Cy3 (lub bg$E dla jednokanałowych)
  # żeby każda sonda była liczona RAZ
  ref_arr_name <- arr_names[1]
  ref_ch_label <- if (is_single_channel) "Cy3 (green.only)" else "Cy3 (G channel)"

  if (is_single_channel) {
    ref_signal <- bg$E[, 1]
    ref_signal_after <- bg$E[expressed, 1]
  } else {
    ref_signal <- bg$G[, 1]
    ref_signal_after <- bg$G[expressed, 1]
  }

  vals_before <- log2(pmax(ref_signal, 1))
  vals_before <- vals_before[is.finite(vals_before)]

  vals_after  <- log2(pmax(ref_signal_after, 1))
  vals_after  <- vals_after[is.finite(vals_after)]

  breaks <- seq(floor(min(vals_before)),
                ceiling(max(vals_before)),
                by = 0.25)

  h_before <- hist(vals_before, breaks = breaks, plot = FALSE)
  h_after  <- hist(vals_after,  breaks = breaks, plot = FALSE)


# ── 6. Dwa panele ────────────────────────────────────────────
  n_removed  <- n_probes - n_after
  n_below_threshold_arr1 <- sum(vals_before < log2(threshold))
  ref_arr_name <- arr_names[1]
  ref_ch_label <- if (is_single_channel) "Cy3 (green.only)" else "Cy3 (G channel)"

  # Density — wszystkie kanały razem (przed filtrem)
  all_vals_all <- unlist(lapply(curves, function(cv)
    log2(pmax(cv$signal, 1))))
  all_vals_all <- all_vals_all[is.finite(all_vals_all)]
  d_all <- density(all_vals_all, na.rm = TRUE, bw = "SJ")

  pdf_path <- file.path(out_dir,
                        paste0("bimodality_perchannel_", arm_name, ".pdf"))
  pdf(pdf_path, width = 20, height = 6)
  par(mfrow = c(1, 3), mar = c(5, 4, 5, 2))

  # ── Panel 1: histogram array 1 ───────────────────────────────
  y_max <- max(h_before$counts, h_after$counts) * 1.15

  plot(h_before, col = adjustcolor("coral", 0.5), border = "white",
       ylim = c(0, y_max),
       main = paste0(arm_name,
                     "\ntotal probes: ", n_probes,
                     "  |  removed (all arrays): ", n_removed,
                     "\narray: '", ref_arr_name, "', ", ref_ch_label,
                     "  |  below threshold: ", n_below_threshold_arr1),
       xlab = paste0("log2 intensity after normexp\n[",
                     ref_arr_name, ", ", ref_ch_label, "]"),
       ylab = "Number of probes",
       cex.main = 0.75)

  plot(h_after, col = adjustcolor("steelblue", 0.6), border = "white",
       add = TRUE)
  abline(v = log2(threshold), col = "darkred", lwd = 2, lty = 2)

  if (n_removed == 0) {
    mtext(paste0("Note: normexp shifted all signals above threshold ",
                 threshold, " - 0 probes removed"),
          side = 3, line = 0.3, cex = 0.65, col = "darkred", font = 3)
  }

  legend("topright", cex = 0.75,
         legend = c(paste0("before (n=", n_probes, ")"),
                    paste0("after  (n=", n_after,  ")"),
                    paste0("threshold log2(", threshold, ")=",
                           round(log2(threshold), 2))),
         fill   = c(adjustcolor("coral", 0.5), adjustcolor("steelblue", 0.6), NA),
         border = c("white", "white", NA),
         lty    = c(NA, NA, 2),
         col    = c(NA, NA, "darkred"),
         lwd    = c(NA, NA, 2),
         merge  = FALSE)

  # ── Panel 2: density wszystkich kanałów ──────────────────────
  plot(d_all,
       main =  paste0(arm_name, " - all channels density\n(",
                     n_curves, " channels x ", n_probes, " probes)"),
       xlab = "log2 intensity after normexp (all channels combined)",
       ylab = "Density",
       col  = "gray40", lwd = 2,
       cex.main = 0.85)
  abline(v = log2(threshold), col = "darkred", lwd = 2, lty = 2)
  legend("topright", cex = 0.75,
         legend = c("all channels", paste0("threshold log2(", threshold, ")")),
         col    = c("gray40", "darkred"),
         lty    = c(1, 2), lwd = 2)

# ── Panel 3: density per channel (individual curves) ─────────
  dens_per_channel <- lapply(curves, function(cv) {
    v <- log2(pmax(cv$signal, 1))
    v <- v[is.finite(v)]
    density(v, na.rm = TRUE, bw = "SJ")
  })

  y_max3   <- max(sapply(dens_per_channel, function(d) max(d$y))) * 1.15
  x_range3 <- range(sapply(dens_per_channel, function(d) range(d$x)))

  plot(NULL, xlim = x_range3, ylim = c(0, y_max3),
       main = paste0(arm_name, " - per-channel density\n(",
                     n_curves, " individual channels)"),
       xlab = "log2 intensity after normexp (per channel)",
       ylab = "Density",
       cex.main = 0.85)

  d_ref <- dens_per_channel[[1]]
  x_low <- d_ref$x[d_ref$x <= log2(threshold)]
  y_low <- d_ref$y[d_ref$x <= log2(threshold)]
  if (length(x_low) > 1)
    polygon(c(x_low, rev(x_low)), c(y_low, rep(0, length(y_low))),
            col = adjustcolor("orange", alpha.f = 0.15), border = NA)

  for (nm in names(dens_per_channel)) {
    role <- curves[[nm]]$role
    col  <- role_col[role]
    lty  <- if (grepl("Cy5", nm)) 2 else 1
    lines(dens_per_channel[[nm]],
          col = adjustcolor(col, 0.6), lwd = 1.2, lty = lty)
  }

  abline(v = log2(threshold), col = "darkred", lwd = 2, lty = 2)

  if (n_curves <= 20) {
    labels <- sapply(names(curves), function(nm) curves[[nm]]$label)
    cols   <- sapply(names(curves), function(nm)
                     adjustcolor(role_col[curves[[nm]]$role], 0.6))
    ltys   <- ifelse(grepl("Cy5", names(curves)), 2, 1)
    legend("topright", cex = 0.6,
           legend = c(labels, paste0("threshold log2(", threshold, ")")),
           col    = c(cols, "darkred"),
           lty    = c(ltys, 2), lwd = 1.5)
  } else {
    legend("topright", cex = 0.7,
           legend = c("ctrl channel (Cy3)", "ctrl channel (Cy5)",
                      "exp channel (Cy3)",  "exp channel (Cy5)",
                      paste0("threshold log2(", threshold, ")"),
                      "region below threshold"),
           col    = c(adjustcolor("steelblue", 0.6), adjustcolor("steelblue", 0.6),
                      adjustcolor("coral", 0.6),     adjustcolor("coral", 0.6),
                      "darkred", adjustcolor("orange", 0.4)),
           lty    = c(1, 2, 1, 2, 2, NA),
           pch    = c(NA, NA, NA, NA, NA, 15),
           lwd    = 1.5)
  }

  dev.off()  # <- DOPIERO TUTAJ
  cat(paste0("    -> Plot saved: ", pdf_path, "\n"))

  # ── 7. Dip test per channel ───────────────────────────────────
  if (requireNamespace("diptest", quietly = TRUE)) {
    cat("    Dip test results:\n")
    for (nm in names(curves)) {
      v <- log2(pmax(curves[[nm]]$signal, 1))
      v <- v[is.finite(v)]
      d <- diptest::dip.test(sample(v, min(5000, length(v))))
      cat(paste0("      ", curves[[nm]]$label,
                 "  D=", round(d$statistic, 5),
                 "  p=", format(d$p.value, digits = 3), "\n"))
    }
  }

  invisible(list(curves = curves, expressed = expressed,
                 n_before = n_probes, n_after = n_after))
}

# ════════════════════════════════════════════════════════════════
# ADNOTACJA — Affymetrix HG-U219 (ARM1, ARM6)
# ════════════════════════════════════════════════════════════════
annotate_affy <- function(expr_mat, arm_label = "affy") {
  cat(paste0(" -> Adnotacja Affymetrix: ", nrow(expr_mat), " probsetów\n"))

  probe_ids <- rownames(expr_mat)

  # 1. GŁÓWNA STRATEGIA: Mapowanie przez dedykowany pakiet hgu219.db
  # Najdokładniejsza metoda dla platformy PrimeView U219
  cat(" -> Próba mapowania przez hgu219.db...\n")
  sym_map <- tryCatch({
    if (!requireNamespace("hgu219.db", quietly = TRUE)) {
      stop("Brak pakietu hgu219.db. Zainstaluj go: BiocManager::install('hgu219.db')")
    }
    AnnotationDbi::mapIds(hgu219.db::hgu219.db,
                          keys      = probe_ids,
                          column    = "SYMBOL",
                          keytype   = "PROBEID",
                          multiVals = "first")
  }, error = function(e) {
    cat(paste0("    -> hgu219.db nieudane: ", e$message, "\n"))
    NULL
  })

  # 2. FALLBACK: Próba przez org.Hs.eg.db (jeśli hgu219 nie ma mapowania)
  if (is.null(sym_map) || sum(!is.na(sym_map)) < 100) {
    cat("    -> Fallback: Próba mapowania przez org.Hs.eg.db...\n")
    sym_map <- tryCatch({
      AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db,
                            keys      = probe_ids,
                            column    = "SYMBOL",
                            keytype   = "PROBEID",
                            multiVals = "first")
    }, error = function(e) NULL)
  }

  # 3. KONTROLA JAKOŚCI
  if (is.null(sym_map) || sum(!is.na(sym_map)) < 100) {
    cat("    !!! Brak adnotacji — zwracam ID sond jako symbole\n")
    sym_map <- setNames(probe_ids, probe_ids)
  }

  # 4. BUDOWANIE RAMKI DANYCH I CZYSZCZENIE
  res_df <- as.data.frame(expr_mat, stringsAsFactors = FALSE)
  res_df$SYMBOL <- as.character(sym_map[probe_ids])

  # Usuwamy wiersze bez symbolu genu
  res_df <- res_df[!is.na(res_df$SYMBOL) & res_df$SYMBOL != "", ]

  # 5. DEDUPLIKACJA (Wybór sondy o najwyższej średniej ekspresji dla danego genu)
  data_cols <- setdiff(colnames(res_df), "SYMBOL")
  res_df$ProbeBrightness <- rowMeans(res_df[, data_cols, drop = FALSE])

  # Sortujemy: Symbol rosnąco, Jasność malejąco
  res_df <- res_df[order(res_df$SYMBOL, -res_df$ProbeBrightness), ]

  # Zostawiamy tylko pierwszy (najlepszy) wiersz dla każdego SYMBOL
  final_df <- res_df[!duplicated(res_df$SYMBOL), ]

  # Finalne kolumny
  final_df <- final_df[, c("SYMBOL", data_cols)]

  # 6. UNIFIKACJA (opcjonalnie, jeśli masz funkcję unify_gene_symbols)
  if (exists("unify_gene_symbols")) {
    final_df$SYMBOL <- unify_gene_symbols(final_df$SYMBOL)
    final_df <- final_df[!is.na(final_df$SYMBOL), ]
    final_df <- final_df[!duplicated(final_df$SYMBOL), ]
  }

  cat(paste0("    -> SUKCES! Zmapowano: ", nrow(final_df), " unikalnych genów\n"))
  return(final_df)
}

# ════════════════════════════════════════════════════════════════
# ARM1 — Affymetrix PrimeView U219  (E-MTAB-7485)
#
# Jednokanałowy. 5 plików CEL kontrolnych.
# Pipeline: read.celfiles → oligo::rma → biomaRt (affy_hg_u219)
# RMA (Robust Multi-array Average) wykonuje korekcję tła, normalizację
# kwantylową i summaryzację probsetów → ~20k genów.
# ════════════════════════════════════════════════════════════════
process_arm1_emtab7485 <- function() {
  cat("\n--- ARM1: E-MTAB-7485 (Affymetrix PrimeView U219) ---\n")

  dir_7485 <- file.path(base_raw,
    "A_way",
    "Affymetrix_PrimeView_Human_Genome_U219_array_plate",
    "E-MTAB-7485",
    "data_control_E-MTAB-7485")

  f_affy <- list.files(dir_7485, pattern = "\\.CEL(\\.gz)?$",
                       recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

  if (length(f_affy) == 0) {
    cat(" Brak plików CEL w E-MTAB-7485\n"); return(NULL)
  }
  cat(paste0("    Znaleziono ", length(f_affy), " plików CEL\n"))

  tryCatch({
    # Usunięto target="core" automat sam dopasuje (zazwyczaj zadziała)
    cat("    -> Wczytywanie plików...\n")
    raw_data <- oligo::read.celfiles(f_affy)

    cat("    -> Przetwarzanie RMA...\n")
    # Proste wywołanie rma bez dodatków
    eset <- oligo::rma(raw_data)

    expr_mat <- Biobase::exprs(eset)

    colnames(expr_mat) <- gsub("\\.CEL(\\.gz)?$", "", basename(f_affy), ignore.case = TRUE)

    cat(paste0("    -> Po RMA: ", nrow(expr_mat), " probsetów\n"))

    # Wywołanie adnotacji
    final_df <- annotate_affy(expr_mat, "affy_A")
    save_prelog2(
        mat      = {tmp <- final_df; tmp[, -1] <- 2^as.matrix(tmp[, -1]); tmp},
        filename = "ctrl_ARM1_E-MTAB-7485.csv",
        note     = "RMA linear intensities (2^RMA), gene symbols"
    )
    write.csv(final_df, "processed_data/exp_affy_A.csv", row.names = FALSE)
    cat("    -> SUKCES! Zapisano: processed_data/exp_affy_A.csv\n")

  }, error = function(e) cat(paste0("    !!! BŁĄD w ARM1: ", e$message, "\n")))
}

# ════════════════════════════════════════════════════════════════
# ARM2 — Agilent 072363 jednokanałowy  (E-MTAB-6351)
#
# Jednokanałowy (green.only = TRUE, tylko kanał Cy3).
# 5 plików TXT (NMA, NMB, NMC, NMSA, NMSB).
# Pipeline: read.maimages (green.only) → normexp → quantile → safe_log2 → biomaRt
# ════════════════════════════════════════════════════════════════
process_arm2_emtab6351 <- function() {
  cat("\n--- ARM2: E-MTAB-6351 (Agilent-072363 SurePrint G3 8x60K) ---\n")

  dir_6351 <- file.path(base_raw,
    "B_way",
    "Agilent-072363_SurePrint_G3_Human_GE_v3_8x60K_Microarray_039494_[Probe_Name_Version]",
    "E-MTAB-6351",
    "data_control_E-MTAB-6351")

  f_6351 <- list.files(dir_6351, pattern = "NM.*\\.txt$",
                       recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

  if (length(f_6351) == 0) {
    cat(" Brak plików TXT w E-MTAB-6351\n"); return(NULL)
  }

  cat(paste0(" Znaleziono ", length(f_6351), " plików\n"))

  tryCatch({
    raw <- read.maimages(f_6351, source = "agilent", green.only = TRUE,
                     columns = list(G = "gMedianSignal"),
                     names = NULL)

    # ── Sprawdzenie wartości przed normexp ────────────────────
    cat("    -> PRZED normexp:\n")
    cat(paste0("       Min wartość:       ", round(min(raw$E, na.rm = TRUE), 4), "\n"))
    cat(paste0("       Wartości <= 0:     ", sum(raw$E <= 0, na.rm = TRUE), "\n"))
    cat(paste0("       Wartości ujemnych: ", sum(raw$E < 0,  na.rm = TRUE), "\n"))

    bg_corr <- backgroundCorrect(raw, method = "normexp")

    # Filtr: sonda musi mieć sygnał > 10 w co najmniej 1 arrayu
    expressed <- rowSums(bg_corr$E > 10) >= 1
    cat(paste0("       Sond po filtrze: ", sum(expressed), " / ", nrow(bg_corr$E), "\n"))
    bg_corr$E <- bg_corr$E[expressed, ]
    probes_filtered <- raw$genes$ProbeName[expressed]

    # ── Sprawdzenie wartości po normexp ───────────────────────
    cat("    -> PO normexp:\n")
    cat(paste0("       Min wartość:       ", round(min(bg_corr$E, na.rm = TRUE), 4), "\n"))
    cat(paste0("       Wartości <= 0:     ", sum(bg_corr$E <= 0, na.rm = TRUE), "\n"))
    cat(paste0("       Wartości ujemnych: ", sum(bg_corr$E < 0,  na.rm = TRUE), "\n"))

    mat <- normalizeBetweenArrays(bg_corr$E, method = "quantile")
    rownames(mat) <- probes_filtered
    

#     rownames(mat) <- raw$genes$ProbeName
    colnames(mat) <- gsub("\\.txt$", "", basename(f_6351), ignore.case = TRUE)

    # 1. SAVE PRE-LOG (wszystkie 5 kolumn surowych)
    save_prelog2(
      mat      = annotate_agilent(mat, platform_id = "072363"),
      filename = "ctrl_ARM2_E-MTAB-6351.csv",
      note     = "normexp intensities"
    )

    # 2. IDENTYFIKACJA KOLUMN
    existing_cols <- colnames(mat)
    cols_avg_NM   <- grep("^NM[ABC]($|_)", existing_cols, value = TRUE)
    cols_avg_NMS  <- grep("^NMS[AB]($|_)", existing_cols, value = TRUE)

    # 3. UŚREDNIANIE LINIOWE
    avg_linear <- matrix(nrow = nrow(mat), ncol = 2)
    rownames(avg_linear) <- rownames(mat)
    colnames(avg_linear) <- c("NM_avg", "NMS_avg")

    if(length(cols_avg_NM) > 0) {
      avg_linear[, "NM_avg"] <- rowMeans(mat[, cols_avg_NM, drop = FALSE])
    }
    if(length(cols_avg_NMS) > 0) {
      avg_linear[, "NMS_avg"] <- rowMeans(mat[, cols_avg_NMS, drop = FALSE])
    }

    # 4. LOGARYTMIZACJA UŚREDNIONYCH WARTOŚCI
    expr_mat <- safe_log2(avg_linear)
    # Rownames już są w avg_linear, ale dla pewności:
    rownames(expr_mat) <- rownames(avg_linear)
    # Colnames są już ustawione w avg_linear: NM_avg i NMS_avg

    cat(paste0(" Sondy przed adnotacją: ", nrow(expr_mat), "\n"))

    # 5. ADNOTACJA I ZAPIS
    final_df <- annotate_agilent(expr_mat, platform_id = "072363")

    write.csv(final_df, "processed_data/exp_agilent_B_6351.csv", row.names = FALSE)
    cat(" Zapisano: processed_data/exp_agilent_B_6351.csv\n")
    cat(paste0(" Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))

  }, error = function(e) cat(paste0("    !!! BŁĄD: ", e$message, "\n")))
}


process_arm3_gse121372 <- function() {
  cat("\n--- ARM3: GSE121372 (Illumina HumanRef-8 v2.0) ---\n")

  dir_illu <- file.path(base_raw, "A_way",
                        "Illumina_humanRef-8_v2.0_expression_beadchip")

  gse_soft <- list.files(dir_illu,
                         pattern    = "GSE121372_family\\.soft\\.gz$",
                         full.names = TRUE)

  if (length(gse_soft) == 0) {
    cat("    !!! Brak pliku GSE121372_family.soft.gz\n"); return(NULL)
  }
  cat(paste0("    -> Wczytuję: ", basename(gse_soft[1]), "\n"))

  tryCatch({
    # ── 1. Wczytanie całego pliku SOFT ───────────────────────
    all_lines <- readLines(gzfile(gse_soft[1]))
    cat(paste0("    -> Wczytano ", length(all_lines), " linii\n"))

    # ── 2. Adnotacje platformy: linie ILMN_* poza tabelami próbek ──
    tbl_start <- grep("^!sample_table_begin", all_lines, ignore.case = TRUE)
    tbl_end   <- grep("^!sample_table_end",   all_lines, ignore.case = TRUE)

    in_sample_table <- logical(length(all_lines))
    for (i in seq_along(tbl_start)) {
      in_sample_table[tbl_start[i]:tbl_end[i]] <- TRUE
    }

    ann_idx  <- grepl("^ILMN_", all_lines) & !in_sample_table
    ann_raw  <- all_lines[ann_idx]
    cat(paste0("    -> Linie adnotacji platformy: ", length(ann_raw), "\n"))

    ann <- read.table(
      text             = paste(ann_raw, collapse = "\n"),
      header           = FALSE,
      sep              = "\t",
      fill             = TRUE,
      col.names        = paste0("V", 1:10),
      stringsAsFactors = FALSE,
      quote            = ""
    )
    ann <- data.frame(
      PROBEID = ann$V1,
      SYMBOL  = ann$V3,
      stringsAsFactors = FALSE
    )
    ann <- ann[!is.na(ann$SYMBOL) & ann$SYMBOL != "" & ann$SYMBOL != "NA", ]
    cat(paste0("    -> Adnotacje: ", nrow(ann), " sond z symbolem\n"))

    # ── 3. Parsowanie tabel próbek ────────────────────────────
    sample_titles <- all_lines[grepl("^!Sample_title", all_lines)]
    sample_names  <- trimws(sub("^!Sample_title\\s*=\\s*", "", sample_titles))
    cat(paste0("    -> Próbki: ", paste(sample_names, collapse = ", "), "\n"))

    n_samples <- length(tbl_start)
    if (n_samples != length(sample_names)) {
      cat(paste0("    !!! Niezgodność: ", n_samples, " tabel vs ",
                 length(sample_names), " tytułów\n"))
    }

    sample_data <- list()
    for (i in seq_len(n_samples)) {
      block <- all_lines[(tbl_start[i] + 1):(tbl_end[i] - 1)]
      block <- block[block != ""]
      df    <- read.table(
        text             = paste(block, collapse = "\n"),
        header           = TRUE,
        sep              = "\t",
        stringsAsFactors = FALSE,
        check.names      = FALSE
      )
      colnames(df) <- c("PROBEID", "VALUE", "Detection_Pval")
      sample_data[[i]] <- df
      cat(paste0("    -> Próbka '", sample_names[i], "': ",
                 nrow(df), " sond\n"))
    }

    # ── 4. Wybór tylko kontroli ───────────────────────────────
    ctrl_idx <- grep("control_24", sample_names, ignore.case = TRUE)
    if (length(ctrl_idx) == 0) {
      cat("    !!! Nie znaleziono próbek 'control_24'\n"); return(NULL)
    }
    ctrl_names <- sample_names[ctrl_idx]
    cat(paste0("    -> Wybrano kontrole: ",
               paste(ctrl_names, collapse = ", "), "\n"))

    # ── 5. Budowanie macierzy sygnału + filtr Pval ───────────
    # VALUE = Normalized intensity — bez backgroundCorrect
    probe_ids <- sample_data[[ctrl_idx[1]]]$PROBEID
    sig_mat  <- matrix(NA_real_, nrow = length(probe_ids), ncol = length(ctrl_idx),
                       dimnames = list(probe_ids, ctrl_names))
    pval_mat <- matrix(NA_real_, nrow = length(probe_ids), ncol = length(ctrl_idx),
                       dimnames = list(probe_ids, ctrl_names))

    for (j in seq_along(ctrl_idx)) {
      df <- sample_data[[ctrl_idx[j]]]
      rownames(df) <- df$PROBEID
      sig_mat[, j]  <- df[probe_ids, "VALUE"]
      pval_mat[, j] <- df[probe_ids, "Detection_Pval"]
    }

    detectable <- rowSums(pval_mat < 0.05, na.rm = TRUE) >= 1
    cat(paste0("    -> Po filtrze Pval < 0.05: ", sum(detectable),
               " / ", nrow(sig_mat), "\n"))
    sig_mat <- sig_mat[detectable, , drop = FALSE]

    # ── 6. save_prelog2 (wartości znormalizowane, przed log2) ─
    {
      sig_df_tmp         <- as.data.frame(sig_mat)
      sig_df_tmp$PROBEID <- rownames(sig_df_tmp)
      merged_tmp         <- merge(ann, sig_df_tmp, by = "PROBEID")
      final_tmp          <- deduplicate_by_brightness(merged_tmp)
      colnames(final_tmp)[colnames(final_tmp) != "SYMBOL"] <- ctrl_names
      save_prelog2(
        mat      = final_tmp,
        filename = "ctrl_ARM3_GSE121372.csv",
        note     = "GeneSpring normalized intensity (no additional background correction)"
      )
    }

    # ── 7. log2 + merge + deduplikacja ───────────────────────
    log2_mat        <- safe_log2(sig_mat)
    log2_df         <- as.data.frame(log2_mat)
    log2_df$PROBEID <- rownames(log2_df)
    merged          <- merge(ann, log2_df, by = "PROBEID")
    final_df        <- deduplicate_by_brightness(merged)
    colnames(final_df)[colnames(final_df) != "SYMBOL"] <- ctrl_names

    write.csv(final_df, "processed_data/exp_illumina_GSE121372.csv",
              row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_illumina_GSE121372.csv\n")
    cat(paste0("    -> Kolumny: ",
               paste(colnames(final_df), collapse = ", "), "\n"))

  }, error = function(e) cat(paste0("    !!! BŁĄD: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# ARM4 — Agilent 012391 dwukanałowy  (GSE92454)
#
# 4 pliki, 2 próbki biologiczne (ControlA, ControlC), schemat dye-swap:
#   GSM913: ControlA-Cy3  vs  TEMA-Cy5   → kanał próbki = Cy3
#   GSM914: ControlA-Cy5  vs  TEMA-Cy3   → kanał próbki = Cy5  (dye-swap)
#   GSM915: ControlC-Cy3  vs  TEMC-Cy5   → kanał próbki = Cy3
#   GSM916: ControlC-Cy5  vs  TEMC-Cy3   → kanał próbki = Cy5  (dye-swap)
# Wynik: 2 kolumny (ctrl_A, ctrl_C) → waga Stouffera √2
# ════════════════════════════════════════════════════════════════

process_arm4_gse92454 <- function() {
  cat("\n--- ARM4: GSE92454 (Agilent-012391) ---\n")

  dir_92454 <- file.path(base_raw,
    "A_way",
    "Agilent-012391_Whole_Human_Genome_Oligo_Microarray_G4112A_(Probe_Name_version)",
    "Series_GSE92454",
    "data_control_vs_experiment_Series_GSE92454")

  # Zamiast sort() – wymuś kolejność po numerze GSM
  gsm_order <- c("GSM2429913", "GSM2429914", "GSM2429915", "GSM2429916")
  files_all  <- list.files(dir_92454, pattern = "\\.txt\\.gz$",
                           full.names = TRUE, ignore.case = TRUE)
  files <- sapply(gsm_order, function(g) {
    hit <- files_all[grepl(g, files_all)]
    if (length(hit) == 0) stop(paste("Brak pliku dla:", g))
    hit
  })

  if (length(files) < 4) {
    cat("    !!! Brak kompletnych plików GSE92454\n"); return(NULL)
  }

  ch <- read_agilent_batch(files)

  # Dye-swap: średnia liniowa per pacjent → potem log2
#   GSM913: ControlA-Cy3  vs  TEMA-Cy5   → kanał kontroli = Cy3
#   GSM914: ControlA-Cy5  vs  TEMA-Cy3   → kanał kontroli = Cy5  (dye-swap)
#   GSM915: ControlC-Cy3  vs  TEMC-Cy5   → kanał kontroli = Cy3
#   GSM916: ControlC-Cy5  vs  TEMC-Cy3   → kanał kontroli = Cy5  (dye-swap)

  # GSM913: Control=Cy3 | GSM914: Control=Cy5
  ctrl_A_mean <- safe_log2(rowMeans(cbind(ch[[1]]$Cy3, ch[[2]]$Cy5)))

  # GSM915: Control=Cy3 | GSM916: Control=Cy5
  ctrl_C_mean <- safe_log2(rowMeans(cbind(ch[[3]]$Cy3, ch[[4]]$Cy5)))

  # mat_raw_ctrl do save_prelog2:
  mat_raw_ctrl <- cbind(
    ctrl_A_S13 = rowMeans(cbind(ch[[1]]$Cy3, ch[[2]]$Cy5)),
    ctrl_C_S15 = rowMeans(cbind(ch[[3]]$Cy3, ch[[4]]$Cy5))
  )
  rownames(mat_raw_ctrl) <- names(ch[[1]]$Cy3)

  save_prelog2(
    mat      = annotate_agilent(mat_raw_ctrl, platform_id = "012391"),
    filename = "ctrl_ARM4_GSE92454.csv",
    note     = "normexp+quantile, dye-swap mean per patient (linear)"
  )

  mat_out <- cbind(ctrl_A = ctrl_A_mean, ctrl_C = ctrl_C_mean)
  rownames(mat_out) <- names(ch[[1]]$Cy3)

  final_df <- annotate_agilent(mat_out, platform_id = "012391")
  write.csv(final_df, "processed_data/exp_agilent_ARM4_GSE92454.csv",
            row.names = FALSE)
  cat("    -> Zapisano: processed_data/exp_agilent_ARM4_GSE92454.csv\n")
  cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))
  cat("    -> Waga Stouffera: sqrt(2) =", round(sqrt(2), 4), "\n")
}

# ════════════════════════════════════════════════════════════════
# ARM5 — Agilent 014850 dwukanałowy  (GSE92453)
#
# Biologicznie: jedna pula 4 pacjentów (C1–C4) jako kontrola,
# obecna w każdym z 38 arrayów jako jeden z kanałów.
#   - 4 arraye pool-vs-pool (C1–C4): OBA kanały = kontrola → 8 kanałów
#   - 34 arraye HLP: jeden kanał = kontrola → 34 kanały
#   Łącznie: 42 kanały kontrolne → uśrednione do 1 wektora
# n_biologiczne = 4 pacjentów → waga Stouffera √1
# ════════════════════════════════════════════════════════════════
process_arm5_gse92453 <- function() {
  cat("\n--- ARM5: GSE92453 (Agilent-014850) ---\n")

  dir_92453 <- file.path(base_raw,
    "A_way",
    "Agilent-014850_Whole_Human_Genome_Microarray_4x44K_G4112F_(Probe_Name_version)",
    "Series_GSE92453",
    "data_control_vs_experiment_Series_GSE92453")

  files <- sort(list.files(dir_92453, pattern = "\\.txt\\.gz$",
                           full.names = TRUE, ignore.case = TRUE))

  if (length(files) == 0) {
    cat("    !!! Brak plików GSE92453\n"); return(NULL)
  }

  all_ch    <- read_agilent_batch(files)
  arr_names <- names(all_ch)
  probes    <- names(all_ch[[1]]$Cy3)

  ctrl_signals <- list()

  # ── 1. Pool-vs-pool ──────────────────────────────────────────
  pool_names <- arr_names[grepl("_C[0-9]+-[35]_C[0-9]+-[35]", arr_names) &
                           !grepl("HLP", arr_names)]
  cat(paste0("    -> Pool-vs-pool arrayów: ", length(pool_names), "\n"))

  for (arr_name in pool_names) {
    ctrl_signals[[paste0(arr_name, "_Cy3")]] <- all_ch[[arr_name]]$Cy3
    ctrl_signals[[paste0(arr_name, "_Cy5")]] <- all_ch[[arr_name]]$Cy5
    cat(paste0("      ", arr_name, " → Cy3 + Cy5\n"))
  }

  # ── 2. HLP arrayów: dye-swap per pacjent ─────────────────────
  hlp_names <- arr_names[grepl("HLP", arr_names)]
  hlp_ids   <- unique(gsub(".*_(HLP[0-9]+)_.*", "\\1", hlp_names))
  cat(paste0("    -> Pacjentów HLP (kontrolny kanał): ",
             length(hlp_ids), "\n"))

  for (hlp in sort(hlp_ids)) {
    # POPRAWKA: negative lookahead (?![0-9]) zapobiega matching HLP1 → HLP15/17/19
    rep1_name <- arr_names[grepl(paste0(hlp, "(?![0-9]).*_3-Control_5"),
                                  arr_names, perl = TRUE)]
    rep2_name <- arr_names[grepl(paste0(hlp, "(?![0-9]).*_5-Control_3"),
                                  arr_names, perl = TRUE)]

    if (length(rep1_name) == 1 && length(rep2_name) == 1) {
      ctrl_signals[[paste0(hlp, "_ctrl")]] <- rowMeans(cbind(
        all_ch[[rep1_name]]$Cy5,
        all_ch[[rep2_name]]$Cy3
      ))
      cat(paste0("      ", hlp, ": ", rep1_name, " (Cy5) + ",
                 rep2_name, " (Cy3)\n"))
    } else {
      cat(paste0("    !!! Brak pary dye-swap dla: ", hlp,
                 " (rep1=", length(rep1_name),
                 ", rep2=", length(rep2_name), ")\n"))
    }
  }

  n_ctrl <- length(ctrl_signals)
  cat(paste0("\n    -> Zebrano ", n_ctrl, " kanałów/wektorów kontrolnych\n"))
  cat(paste0("       (", length(pool_names) * 2, " z pool-vs-pool + ",
             length(hlp_ids), " z HLP dye-swap)\n"))

  if (n_ctrl == 0) {
    cat("    !!! Brak kanałów kontrolnych\n"); return(NULL)
  }

  # ── 3. Uśrednianie liniowe → log2 ────────────────────────────
  ctrl_mat  <- do.call(cbind, ctrl_signals)
  ctrl_mean <- rowMeans(ctrl_mat)
  names(ctrl_mean) <- probes

  cat(paste0("    -> Uśredniono ", n_ctrl,
             " wektorów → 1 wektor (n_bio=1, waga √1=1.0)\n"))

  # ── 4. save_prelog2 ───────────────────────────────────────────
  save_prelog2(
    mat = annotate_agilent(
      matrix(ctrl_mean, ncol = 1,
             dimnames = list(probes, "ctrl_pool_mean")),
      platform_id = "014850"),
    filename = "ctrl_ARM5_GSE92453.csv",
    note     = "normexp+quantile, dye-swap corrected pool mean (linear)"
  )

  # ── 5. Log2 i zapis ───────────────────────────────────────────
  mat_out  <- matrix(safe_log2(ctrl_mean), ncol = 1,
                       dimnames = list(probes, "ctrl_pool_mean"))
  final_df <- annotate_agilent(mat_out, platform_id = "014850")

  write.csv(final_df, "processed_data/exp_agilent_ARM5_GSE92453.csv",
            row.names = FALSE)
  cat("    -> Zapisano: processed_data/exp_agilent_ARM5_GSE92453.csv\n")
  cat("    -> Kolumna: ctrl_pool_mean (n_bio=1, waga √1=1.0)\n")
}

# ════════════════════════════════════════════════════════════════
# ARM6 — Affymetrix PrimeView U219  (E-MTAB-7793)
#
# Jednokanałowy. 5 plików CEL — wszystkie kontrole (KRA_U219_C* i G*).
# Pipeline identyczny z ARM1: read.celfiles → oligo::rma → biomaRt
# n_bio=5  waga=√5
# ════════════════════════════════════════════════════════════════
process_arm6_emtab7793 <- function() {
  cat("\n--- ARM6: E-MTAB-7793 (Affymetrix PrimeView U219) ---\n")

  dir_7793 <- file.path(base_raw,
      "A_way",
      "Affymetrix_PrimeView_Human_Genome_U219_array_plate",
      "E-MTAB-7793",
      "data_control_E-MTAB-7793")   # ← tylko podkatalog kontrolny

  f_affy <- list.files(dir_7793, pattern = "\\.CEL(\\.gz)?$",
                       recursive = FALSE, full.names = TRUE, ignore.case = TRUE)
  if (length(f_affy) == 0) {
    cat("    !!! Brak plików CEL w E-MTAB-7793\n"); return(NULL)
  }
  cat(paste0("    Znaleziono ", length(f_affy), " plików CEL\n"))

  tryCatch({
    Sys.setenv(OMP_NUM_THREADS = "1", OPENBLAS_NUM_THREADS = "1")
# ReadAffy zwraca AffyBatch, oligo::rma tego nie przyjmuje
    raw_data <- oligo::read.celfiles(f_affy, verbose = FALSE)
#     raw_data <- affy::ReadAffy(filenames = f_affy)
#     eset     <- affy::rma(raw_data)
    eset <- oligo::rma(raw_data)
    expr_mat <- Biobase::exprs(eset)
    colnames(expr_mat) <- gsub("\\.CEL(\\.gz)?$", "", basename(f_affy), ignore.case = TRUE)
    final_df <- annotate_affy(expr_mat, "affy_A")

    save_prelog2(
#         mat      = {tmp <- final_df; tmp[, -1] <- 2^tmp[, -1]; tmp},
        mat      = {tmp <- final_df; tmp[, -1] <- 2^as.matrix(tmp[, -1]); tmp},

        filename = "ctrl_ARM6_E-MTAB-7793.csv",
        note     = "RMA linear intensities (2^RMA), gene symbols"
    )

    write.csv(final_df, "processed_data/exp_affy_ARM6_E-MTAB-7793.csv", row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_affy_ARM6_E-MTAB-7793.csv\n")
    cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))

  }, error = function(e) cat(paste0("    !!! BŁĄD: ", e$message, "\n")))
}

# ════════════════════════════════════════════════════════════════
# ARM7 — Illumina HiSeq 2500 RNA-seq  (GSE????? / SRP?????)
#
# 4 próbki kontrolne: SRR11305064–SRR11305067
# Pipeline: featureCounts (counts surowe) → filtr CPM → log2(CPM+1)
#           → adnotacja ENSEMBL → SYMBOL → deduplikacja
#
# UWAGA: Surowe RNA-seq counts NIE są normalizowane metodami
# mikromacierzowymi (brak normexp, LOESS, quantile).
# Transformacja log2(CPM+1) służy tylko do ujednolicenia skali
# z pozostałymi ARM-ami przed sumowaniem Stouffera.
#
# n_bio = 4  (weryfikuj w metadanych SRA: 4 × biologiczne replikaty)
# waga Stouffera = √4 = 2.0
# ════════════════════════════════════════════════════════════════
process_arm7_rnaseq <- function(
    counts_file = NULL,   # ścieżka do counts_arm7.txt; NULL = autodetekcja
    n_bio       = 4,      # liczba replikatów biologicznych → waga = √n_bio
    min_cpm     = 1,      # próg CPM dla filtru ekspresji
    min_samples = 4       # minimalna liczba próbek spełniających próg CPM
) {

  cat("\n--- ARM7: RNA-seq HiSeq 2500 (featureCounts → log2 CPM) ---\n")
  cat(paste0("    n_bio = ", n_bio, "  →  waga Stouffera = √", n_bio,
             " = ", round(sqrt(n_bio), 4), "\n"))

  # ── 1. Lokalizacja pliku counts ──────────────────────────────
  if (is.null(counts_file)) {
    search_dirs <- c(
      file.path(base_raw, "B_way",
                "Illumina_HiSeq_2500_(Homo_sapiens)", "counts"),
      "counts",
      "."
    )
    for (d in search_dirs) {
      candidate <- file.path(d, "counts_arm7.txt")
      if (file.exists(candidate)) {
        counts_file <- candidate
        break
      }
    }
  }

  if (is.null(counts_file) || !file.exists(counts_file)) {
    cat("    !!! Nie znaleziono counts_arm7.txt — sprawdź ścieżkę\n")
    cat(paste0("    Szukano w: ", paste(search_dirs, collapse = ", "), "\n"))
    return(NULL)
  }
  cat(paste0("    -> Wczytuję: ", counts_file, "\n"))

  # ── 2. Wczytanie counts (featureCounts ma 1 linię komentarza "#") ──
  tryCatch({
    raw <- read.table(
      counts_file,
      header           = TRUE,
      sep              = "\t",
      comment.char     = "#",
      stringsAsFactors = FALSE,
      check.names      = FALSE
    )

    # Kolumny featureCounts: Geneid Chr Start End Strand Length bam/SRR*.bam
    count_cols <- grep("\\.bam$", colnames(raw), value = TRUE)
    if (length(count_cols) == 0) {
      # Fallback: wszystkie kolumny po 'Length'
      len_idx    <- which(colnames(raw) == "Length")
      count_cols <- colnames(raw)[(len_idx + 1):ncol(raw)]
    }

    gene_ids   <- raw$Geneid
    counts_mat <- as.matrix(raw[, count_cols, drop = FALSE])
    rownames(counts_mat) <- gene_ids

    # Uproszczone nazwy kolumn: SRR11305064 zamiast bam/SRR11305064.bam
    colnames(counts_mat) <- gsub("^.*/|bam/|\\.bam$", "",
                                 colnames(counts_mat))

    cat(paste0("    -> Wczytano: ", nrow(counts_mat), " genów × ",
               ncol(counts_mat), " próbek\n"))
    cat(paste0("    -> Próbki: ",
               paste(colnames(counts_mat), collapse = ", "), "\n"))

    # ── 3. Filtr niskiej ekspresji (CPM) ────────────────────────
    # CPM = counts / (suma kolumny) × 1e6
    lib_sizes  <- colSums(counts_mat)
    cpm_mat    <- sweep(counts_mat, 2, lib_sizes / 1e6, FUN = "/")
    keep       <- rowSums(cpm_mat >= min_cpm) >= min_samples
    counts_flt <- counts_mat[keep, , drop = FALSE]

    cat(paste0("    -> Po filtrze CPM ≥ ", min_cpm, " w ≥ ", min_samples,
               " próbkach: ", sum(keep), " / ", nrow(counts_mat),
               " genów pozostało\n"))

    # ── 4. Normalizacja: log2(CPM + 1) ──────────────────────────
    # Ponowne obliczenie CPM po filtrowaniu (te same lib_sizes)
    cpm_flt    <- sweep(counts_flt, 2, lib_sizes / 1e6, FUN = "/")



    # cpm_flt = CPM po filtrze, przed log2(CPM+1): "przed log2"
    {
      clean_ids_cpm <- gsub("\\.[0-9]+$", "", rownames(cpm_flt))
      sym_map_cpm   <- tryCatch(
        mapIds(org.Hs.eg.db, keys = clean_ids_cpm, column = "SYMBOL",
               keytype = "ENSEMBL", multiVals = "first"),
        error = function(e) setNames(clean_ids_cpm, clean_ids_cpm)
      )
      cpm_df        <- as.data.frame(round(cpm_flt, 4))
      cpm_df$SYMBOL <- as.character(sym_map_cpm[clean_ids_cpm])
      cpm_df        <- cpm_df[!is.na(cpm_df$SYMBOL) & cpm_df$SYMBOL != "" &
                                 cpm_df$SYMBOL != "NA", ]
      data_cols_cpm          <- setdiff(colnames(cpm_df), "SYMBOL")
      cpm_df$ProbeBrightness <- rowMeans(cpm_df[, data_cols_cpm, drop = FALSE])
      cpm_df <- cpm_df[order(cpm_df$SYMBOL, -cpm_df$ProbeBrightness), ]
      cpm_df <- cpm_df[!duplicated(cpm_df$SYMBOL), ]
      cpm_df$SYMBOL <- unify_gene_symbols(cpm_df$SYMBOL)
      cpm_df <- cpm_df[!is.na(cpm_df$SYMBOL) & !duplicated(cpm_df$SYMBOL),
                       c("SYMBOL", data_cols_cpm)]
      save_prelog2(cpm_df, "ctrl_ARM7_GSE146955.csv", note = "CPM (pre log2(CPM+1))")
    }


    log2cpm    <- log2(cpm_flt + 1)

    cat(paste0("    -> Transformacja: log2(CPM + 1), zakres: [",
               round(min(log2cpm), 2), ", ",
               round(max(log2cpm), 2), "]\n"))

    # ── 5. Mapowanie ENSEMBL ID → SYMBOL ────────────────────────
    ensembl_ids <- rownames(log2cpm)

    # Usuń sufiks wersji: ENSG00000228037.5 → ENSG00000228037
    clean_ids <- gsub("\\.[0-9]+$", "", ensembl_ids)

    cat("    -> Mapowanie ENSEMBL → SYMBOL (org.Hs.eg.db)...\n")
    sym_map <- tryCatch(
      mapIds(org.Hs.eg.db,
             keys      = clean_ids,
             column    = "SYMBOL",
             keytype   = "ENSEMBL",
             multiVals = "first"),
      error = function(e) {
        cat(paste0("    !!! org.Hs.eg.db niedostępne: ", e$message, "\n"))
        NULL
      }
    )

    # Fallback: biomaRt jeśli org.Hs.eg.db nie działa lub ma luki
    if (is.null(sym_map) || sum(!is.na(sym_map)) < 0.5 * length(clean_ids)) {
      cat("    -> Fallback: biomaRt ENSEMBL → SYMBOL...\n")
      mart <- get_mart()
      if (!is.null(mart)) {
        bm_res <- tryCatch(
          biomaRt::getBM(
            attributes = c("ensembl_gene_id", "external_gene_name"),
            filters    = "ensembl_gene_id",
            values     = unique(clean_ids),
            mart       = mart
          ),
          error = function(e) {
            cat(paste0("    !!! biomaRt błąd: ", e$message, "\n"))
            NULL
          }
        )
        if (!is.null(bm_res) && nrow(bm_res) > 0) {
          bm_map      <- setNames(bm_res$external_gene_name,
                                  bm_res$ensembl_gene_id)
          sym_map     <- bm_map[clean_ids]
          names(sym_map) <- clean_ids
        }
      }
    }

    if (is.null(sym_map)) {
      cat("    !!! Brak adnotacji — używam ENSEMBL ID jako SYMBOL\n")
      sym_map <- setNames(clean_ids, clean_ids)
    }

    # ── 6. Złożenie tabeli i deduplikacja ────────────────────────
    res_df         <- as.data.frame(log2cpm, stringsAsFactors = FALSE)
    res_df$SYMBOL  <- as.character(sym_map[clean_ids])
    res_df         <- res_df[!is.na(res_df$SYMBOL) & res_df$SYMBOL != "" &
                               res_df$SYMBOL != "NA", ]

    # deduplicate_by_brightness: zachowuje najjaśniejszą sondę per gen
    # (tutaj "sonda" = wiersz ENSEMBL ID)
    data_cols             <- setdiff(colnames(res_df), "SYMBOL")
    res_df$ProbeBrightness <- rowMeans(res_df[, data_cols, drop = FALSE])
    res_df                <- res_df[order(res_df$SYMBOL,
                                          -res_df$ProbeBrightness), ]
    final_df              <- res_df[!duplicated(res_df$SYMBOL), ]
    final_df              <- final_df[, c("SYMBOL", data_cols)]

    # Unifikacja symboli (alias → oficjalny HGNC)
    final_df$SYMBOL <- unify_gene_symbols(final_df$SYMBOL)
    final_df        <- final_df[!is.na(final_df$SYMBOL), ]
    final_df        <- final_df[!duplicated(final_df$SYMBOL), ]

    cat(paste0("    -> Po deduplikacji: ", nrow(final_df), " genów\n"))

    # ── 7. Zapis ─────────────────────────────────────────────────
    out_path <- "processed_data/exp_rnaseq_ARM7.csv"
    write.csv(final_df, out_path, row.names = FALSE)
    cat(paste0("    -> Zapisano: ", out_path, "\n"))
    cat(paste0("    -> Kolumny: ",
               paste(colnames(final_df), collapse = ", "), "\n"))
    cat(paste0("    -> Waga Stouffera dla tego ARM-a: sqrt(",
               n_bio, ") = ", round(sqrt(n_bio), 4), "\n"))

    return(invisible(final_df))

  }, error = function(e) {
    cat(paste0("    !!! BŁĄD ARM7: ", e$message, "\n"))
    return(NULL)
  })
}


# ════════════════════════════════════════════════════════════════
# ARM8 — Kawka et al. (zewnętrzny Excel, mikromacierz)
#
# Plik: Kawka_all_n=4.xlsx
# Próbki young (bez TGF): X01, X05, X09, KX1
# Wartości: już znormalizowane log2
# n_bio = 4  waga = √4 = 2.0
# ════════════════════════════════════════════════════════════════
process_arm8_kawka <- function() {
  cat("\n--- ARM8: Kawka_all_n=4 (zewnętrzny Excel, young n=4) ---\n")

  xlsx_path <- file.path(base_raw,
    "A_way",
    "Kawka_all_n=4.xlsx")

  if (!file.exists(xlsx_path)) {
    cat("    !!! Brak pliku:", xlsx_path, "\n"); return(NULL)
  }

  tryCatch({
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Zainstaluj pakiet: install.packages('readxl')")

    df <- readxl::read_excel(xlsx_path)
    cat(paste0("    -> Wczytano: ", nrow(df), " wierszy × ",
               ncol(df), " kolumn\n"))

    # Kolumny young (bez TGF) — 4 replikaty biologiczne
    young_cols <- c(
      "X01.KAWKA.GRUDZIEN.ga.cel",
      "X05.KAWKA.GRUDZIEN.ga.cel",
      "X09.KAWKA.GRUDZIEN_1.ga.cel",
      "KX1.ga.cel"
    )

    missing_cols <- setdiff(young_cols, colnames(df))
    if (length(missing_cols) > 0) {
      cat("    !!! Brakujące kolumny:", paste(missing_cols, collapse = ", "), "\n")
      cat("    -> Dostępne kolumny:", paste(colnames(df)[1:20], collapse = ", "), "\n")
      return(NULL)
    }

    # Wyciągnij SYMBOL
    if (!"SYMBOL" %in% colnames(df)) {
      cat("    !!! Brak kolumny SYMBOL\n")
      cat("    -> Kolumny:", paste(colnames(df), collapse = ", "), "\n")
      return(NULL)
    }

    expr_mat <- as.data.frame(df[, c("SYMBOL", young_cols)])
    expr_mat  <- expr_mat[!is.na(expr_mat$SYMBOL) & expr_mat$SYMBOL != "", ]
    expr_mat  <- expr_mat[!duplicated(expr_mat$SYMBOL), ]



    rownames(expr_mat) <- expr_mat$SYMBOL
    expr_mat$SYMBOL    <- NULL

    # Konwersja na numeric (Excel czasem wczytuje jako character)
    expr_mat <- as.data.frame(apply(expr_mat, 2, as.numeric))
    rownames(expr_mat) <- df$SYMBOL[!is.na(df$SYMBOL) &
                                     df$SYMBOL != ""][seq_len(nrow(expr_mat))]

    # Unifikacja symboli
    expr_mat$SYMBOL <- unify_gene_symbols(rownames(expr_mat))
    expr_mat <- expr_mat[!is.na(expr_mat$SYMBOL) & expr_mat$SYMBOL != "", ]

    # Wybierz najjaśniejszą sondę per gen
    expr_mat$ProbeBrightness <- rowMeans(expr_mat[, young_cols, drop = FALSE],
                                          na.rm = TRUE)
    expr_mat <- expr_mat[order(expr_mat$SYMBOL, -expr_mat$ProbeBrightness), ]
    expr_mat <- expr_mat[!duplicated(expr_mat$SYMBOL), ]

    final_df <- expr_mat[, c("SYMBOL", young_cols)]



    save_prelog2(
      mat = {
        tmp <- final_df
        tmp[, young_cols] <- 2^as.matrix(tmp[, young_cols])
        tmp
      },
      filename = "ctrl_ARM8_Kawka_young.csv",   # bez NOTE-already-log2
      note     = "2^log2 (back-transformed from Kawka Excel log2 values)"
    )



    write.csv(final_df, "processed_data/exp_arm8_kawka.csv",
              row.names = FALSE)
    cat(paste0("    -> SUKCES! Zmapowano: ", nrow(final_df), " genów\n"))
    cat("    -> Zapisano: processed_data/exp_arm8_kawka.csv\n")
    cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))
    cat("    -> Waga Stouffera: sqrt(4) = 2.0\n")

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM8: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# URUCHOMIENIE
# ════════════════════════════════════════════════════════════════
process_arm1_emtab7485()
process_arm2_emtab6351()
process_arm3_gse121372()
process_arm4_gse92454()
process_arm5_gse92453()
process_arm6_emtab7793()
process_arm7_rnaseq()
process_arm8_kawka()


cat("\n--- KONIEC: przetwarzanie wszystkich ARM-ów zakończone ---\n")


# ============================================================
# main_experimental_extension.R
#
# Rozszerzenie main.R o dane EKSPERYMENTALNE
#
# Nowe ARM-y (eksperymentalne):
#
# ARM8_TGF  — Kawka et al. Excel, young+TGF   n_bio=4  waga=√4
#             kolumny: X02, X06, X10, KX2
#
# ARM9_SV      — GSE248762 Illumina NovaSeq 6000
# ARM9_LV_NOUF — GSE248762 Illumina NovaSeq 6000   (RNA-seq)
# ARM9_LV_UF   — GSE248762 Illumina NovaSeq 6000
#
# ARM3_TGF  — GSE121372 Illumina HumanRef-8 v2.0
#             Próbki TGF-β1: 6h i 24h (dotychczas pomijane)
#
# ARM4_EXP  — GSE92454 Agilent-012391 dwukanałowy
#             Kanały eksperymentalne: TEMA (TGF+IL treated)
#
# ARM5_EPI     — GSE92453 Agilent-014850 dwukanałowy
# ARM5_NOEPI   — GSE92453 Agilent-014850 dwukanałowy
#             Próbki HLP rozdzielone wg Epi / NoEpi
#
# ARM6_E0   — E-MTAB-7793 Affymetrix U219
#             Próbki E0 (baseline przed ekspozycją na PDF)
#
# ARM7_STR  — GSE146955 RNA-seq, próbki STR (stretch)
#
# ============================================================
# UWAGA: Ten plik należy source()-ować PO main.R, ponieważ
# korzysta z helperów: safe_log2, unify_gene_symbols, get_mart,
# deduplicate_by_brightness, annotate_affy, annotate_agilent,
# read_agilent_batch, base_raw
# ============================================================


# ════════════════════════════════════════════════════════════════
# ARM8_TGF — Kawka et al. young + TGF-β1  (n_bio=4, waga=√4)
#
# Ten sam plik Excel co ARM8 kontrolny.
# Kolumny TGF: X02, X06, X10, KX2
# Wartości: już znormalizowane log2 (identycznie jak ARM8_ctrl)
# ════════════════════════════════════════════════════════════════
process_arm8_kawka_tgf <- function() {
  cat("\n--- ARM8_TGF: Kawka_all_n=4 (young + TGF-β1, n=4) ---\n")

  xlsx_path <- file.path(base_raw, "A_way", "Kawka_all_n=4.xlsx")

  if (!file.exists(xlsx_path)) {
    cat("    !!! Brak pliku:", xlsx_path, "\n"); return(NULL)
  }

  tryCatch({
    if (!requireNamespace("readxl", quietly = TRUE))
      stop("Zainstaluj pakiet: install.packages('readxl')")

    df <- readxl::read_excel(xlsx_path)
    cat(paste0("    -> Wczytano: ", nrow(df), " wierszy × ",
               ncol(df), " kolumn\n"))
    cat(paste0("    -> Wszystkie kolumny: ",
               paste(colnames(df), collapse = ", "), "\n"))

    # Kolumny TGF-β1 treated — 4 replikaty biologiczne
    # Wzorzec: X02*, X06*, X10*, KX2* (dopasowanie elastyczne)
    tgf_pattern <- "^(X02|X06|X10|KX2)"
    tgf_cols    <- grep(tgf_pattern, colnames(df), value = TRUE)

    if (length(tgf_cols) == 0) {
      cat("    !!! Nie znaleziono kolumn TGF (X02/X06/X10/KX2)\n")
      cat("    -> Dostępne kolumny:", paste(colnames(df), collapse = ", "), "\n")
      return(NULL)
    }
    cat(paste0("    -> Kolumny TGF: ", paste(tgf_cols, collapse = ", "), "\n"))

    if (!"SYMBOL" %in% colnames(df)) {
      cat("    !!! Brak kolumny SYMBOL\n"); return(NULL)
    }

    expr_df <- as.data.frame(df[, c("SYMBOL", tgf_cols)])
    expr_df  <- expr_df[!is.na(expr_df$SYMBOL) & expr_df$SYMBOL != "", ]

    # Konwersja na numeric
    for (col in tgf_cols) {
      expr_df[[col]] <- as.numeric(expr_df[[col]])
    }

    # Deduplikacja: najjaśniejsza sonda per gen
    expr_df$ProbeBrightness <- rowMeans(expr_df[, tgf_cols, drop = FALSE],
                                         na.rm = TRUE)
    expr_df <- expr_df[order(expr_df$SYMBOL, -expr_df$ProbeBrightness), ]
    expr_df <- expr_df[!duplicated(expr_df$SYMBOL), ]

    # Unifikacja symboli
    expr_df$SYMBOL <- unify_gene_symbols(expr_df$SYMBOL)
    expr_df <- expr_df[!is.na(expr_df$SYMBOL) & expr_df$SYMBOL != "", ]
    expr_df <- expr_df[!duplicated(expr_df$SYMBOL), ]

    final_df <- expr_df[, c("SYMBOL", tgf_cols)]

    save_prelog2(
      mat = {
        tmp <- final_df
        tmp[, tgf_cols] <- 2^tmp[, tgf_cols]
        tmp
      },
      filename = "exp_ARM8_Kawka_TGF.csv",   # bez NOTE-already-log2
      note     = "2^log2 (back-transformed from Kawka Excel log2 values)"
    )

    write.csv(final_df, "processed_data/exp_arm8_kawka_tgf.csv",
              row.names = FALSE)
    cat(paste0("    -> SUKCES! Zmapowano: ", nrow(final_df), " genów\n"))
    cat("    -> Zapisano: processed_data/exp_arm8_kawka_tgf.csv\n")
    cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))
    cat("    -> Waga Stouffera: sqrt(4) = 2.0\n")

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM8_TGF: ", e$message, "\n")))
}


process_arm3_gse121372_tgf <- function() {
  cat("\n--- ARM3_TGF: GSE121372 (Illumina HumanRef-8 v2.0, TGF-β1) ---\n")

  dir_illu <- file.path(base_raw, "A_way",
                        "Illumina_humanRef-8_v2.0_expression_beadchip")
  gse_soft <- list.files(dir_illu,
                         pattern    = "GSE121372_family\\.soft\\.gz$",
                         full.names = TRUE)

  if (length(gse_soft) == 0) {
    cat("    !!! Brak pliku GSE121372_family.soft.gz\n"); return(NULL)
  }

  tryCatch({
    # ── 1. Wczytanie całego pliku SOFT ───────────────────────
    all_lines <- readLines(gzfile(gse_soft[1]))
    cat(paste0("    -> Wczytano ", length(all_lines), " linii\n"))

    # ── 2. Adnotacje platformy ────────────────────────────────
    tbl_start <- grep("^!sample_table_begin", all_lines, ignore.case = TRUE)
    tbl_end   <- grep("^!sample_table_end",   all_lines, ignore.case = TRUE)

    in_sample_table <- logical(length(all_lines))
    for (i in seq_along(tbl_start)) {
      in_sample_table[tbl_start[i]:tbl_end[i]] <- TRUE
    }

    ann_idx <- grepl("^ILMN_", all_lines) & !in_sample_table
    ann_raw <- all_lines[ann_idx]
    ann <- read.table(text = paste(ann_raw, collapse = "\n"),
                      header = FALSE, sep = "\t", fill = TRUE,
                      col.names = paste0("V", 1:10),
                      stringsAsFactors = FALSE, quote = "")
    ann <- data.frame(PROBEID = ann$V1, SYMBOL = ann$V3,
                      stringsAsFactors = FALSE)
    ann <- ann[!is.na(ann$SYMBOL) & ann$SYMBOL != "" & ann$SYMBOL != "NA", ]
    cat(paste0("    -> Adnotacje: ", nrow(ann), " sond z symbolem\n"))

    # ── 3. Nazwy próbek ───────────────────────────────────────
    sample_titles <- all_lines[grepl("^!Sample_title", all_lines)]
    sample_names  <- trimws(sub("^!Sample_title\\s*=\\s*", "", sample_titles))
    cat(paste0("    -> Próbki: ", paste(sample_names, collapse = ", "), "\n"))

    n_samples <- length(tbl_start)

    # ── 4. Wczytanie tabel próbek ─────────────────────────────
    sample_data <- list()
    for (i in seq_len(n_samples)) {
      block <- all_lines[(tbl_start[i] + 1):(tbl_end[i] - 1)]
      block <- block[block != ""]
      df    <- read.table(text = paste(block, collapse = "\n"),
                          header = TRUE, sep = "\t",
                          stringsAsFactors = FALSE, check.names = FALSE)
      colnames(df) <- c("PROBEID", "VALUE", "Detection_Pval")
      sample_data[[i]] <- df
    }

    # ── 5. Wybór próbek TGF ───────────────────────────────────
    tgf_idx <- grep("TGF.*24", sample_names, ignore.case = TRUE)
    if (length(tgf_idx) == 0) {
      cat("    !!! Nie znaleziono próbek TGF.*24\n"); return(NULL)
    }
    tgf_names <- sample_names[tgf_idx]
    cat(paste0("    -> Wybrano TGF: ", paste(tgf_names, collapse = ", "), "\n"))

    # ── 6. Budowanie macierzy sygnału + filtr Pval ───────────
    # VALUE = Normalized intensity — bez backgroundCorrect
    probe_ids <- sample_data[[tgf_idx[1]]]$PROBEID          # ← tgf_idx
    sig_mat  <- matrix(NA_real_, nrow = length(probe_ids), ncol = length(tgf_idx),
                       dimnames = list(probe_ids, tgf_names)) # ← tgf_names
    pval_mat <- matrix(NA_real_, nrow = length(probe_ids), ncol = length(tgf_idx),
                       dimnames = list(probe_ids, tgf_names)) # ← tgf_names

    for (j in seq_along(tgf_idx)) {                          # ← tgf_idx
      df <- sample_data[[tgf_idx[j]]]                        # ← tgf_idx
      rownames(df) <- df$PROBEID
      sig_mat[, j]  <- df[probe_ids, "VALUE"]
      pval_mat[, j] <- df[probe_ids, "Detection_Pval"]
    }

    detectable <- rowSums(pval_mat < 0.05, na.rm = TRUE) >= 1
    cat(paste0("    -> Po filtrze Pval < 0.05: ", sum(detectable),
               " / ", nrow(sig_mat), "\n"))
    sig_mat <- sig_mat[detectable, , drop = FALSE]

    # ── 7. save_prelog2 (wartości znormalizowane, przed log2) ─
    {
      sig_df_tmp         <- as.data.frame(sig_mat)
      sig_df_tmp$PROBEID <- rownames(sig_df_tmp)
      merged_tmp         <- merge(ann, sig_df_tmp, by = "PROBEID")
      final_tmp          <- deduplicate_by_brightness(merged_tmp)
      colnames(final_tmp)[colnames(final_tmp) != "SYMBOL"] <- tgf_names
      save_prelog2(
        mat      = final_tmp,
        filename = "exp_ARM3_GSE121372_TGF.csv",
        note     = "GeneSpring normalized intensity (no additional background correction)"
      )
    }

    # ── 8. log2 + merge + deduplikacja ───────────────────────
    log2_mat        <- safe_log2(sig_mat)
    log2_df         <- as.data.frame(log2_mat)
    log2_df$PROBEID <- rownames(log2_df)
    merged          <- merge(ann, log2_df, by = "PROBEID")
    final_df        <- deduplicate_by_brightness(merged)
    colnames(final_df)[colnames(final_df) != "SYMBOL"] <- tgf_names

    write.csv(final_df, "processed_data/exp_illumina_GSE121372_tgf.csv",
              row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_illumina_GSE121372_tgf.csv\n")
    cat(paste0("    -> Kolumny: ",
               paste(colnames(final_df), collapse = ", "), "\n"))

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM3_TGF: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# ARM4_EXP — GSE92454 Agilent-012391 dwukanałowy
#
# Ten sam plik co ARM4 kontrolny. Schemat dye-swap:
#   GSM913: ControlA-Cy3  vs  TEMA-Cy5   → kanał eksperymentalny = Cy5
#   GSM914: ControlA-Cy5  vs  TEMA-Cy3   → kanał eksperymentalny = Cy3 (dye-swap)
#   GSM915: ControlC-Cy3  vs  TEMC-Cy5   → kanał eksperymentalny = Cy5
#   GSM916: ControlC-Cy5  vs  TEMC-Cy3   → kanał eksperymentalny = Cy3 (dye-swap)
# Wynik: 2 kolumny (exp_TEMA, exp_TEMC)
# ════════════════════════════════════════════════════════════════

process_arm4_gse92454_exp <- function() {
  cat("\n--- ARM4_EXP: GSE92454 (TEMA/TEMC treated) ---\n")

  dir_92454 <- file.path(base_raw,
    "A_way",
    "Agilent-012391_Whole_Human_Genome_Oligo_Microarray_G4112A_(Probe_Name_version)",
    "Series_GSE92454",
    "data_control_vs_experiment_Series_GSE92454")

  gsm_order <- c("GSM2429913", "GSM2429914", "GSM2429915", "GSM2429916")
  files_all  <- list.files(dir_92454, pattern = "\\.txt\\.gz$",
                           full.names = TRUE, ignore.case = TRUE)
  files <- sapply(gsm_order, function(g) {
    hit <- files_all[grepl(g, files_all)]
    if (length(hit) == 0) stop(paste("Brak pliku dla:", g))
    hit
  })

  if (length(files) < 4) {
    cat("    !!! Brak kompletnych plików GSE92454 (potrzeba 4)\n"); return(NULL)
  }

  ch <- read_agilent_batch(files)


  # ── DIAGNOSTYKA ──────────────────────────────────────────────
  cat("\n  === DIAGNOSTYKA ARM4_EXP ===\n")
  cat("  Kolejność arrayów:\n")
  for (i in seq_along(ch)) {
    cat(sprintf("    ch[[%d]] = %s\n", i, names(ch)[i]))
  }

  markers <- c("VIM", "ACTA2", "FN1", "COL1A1", "SERPINE1")
  cat("\n  Wartości liniowe per kanał dla genów markerowych:\n")
  cat(sprintf("  %-12s  %12s  %12s  %12s  %12s\n",
              "GENE", "ch1_Cy3(ctrl_A)", "ch1_Cy5(TEMA)",
              "ch2_Cy5(ctrl_A)", "ch2_Cy3(TEMA)"))
  for (g in markers) {
    if (g %in% names(ch[[1]]$Cy3)) {
      cat(sprintf("  %-12s  %12.2f  %12.2f  %12.2f  %12.2f\n",
                  g,
                  ch[[1]]$Cy3[g],
                  ch[[1]]$Cy5[g],
                  ch[[2]]$Cy5[g],
                  ch[[2]]$Cy3[g]))
    }
  }

  cat("\n  Ratio TEMA/ctrl_A (powinno być >1 dla markerów EMT):\n")
  for (g in markers) {
    if (g %in% names(ch[[1]]$Cy3)) {
      ctrl_mean <- mean(c(ch[[1]]$Cy3[g], ch[[2]]$Cy5[g]))
      exp_mean  <- mean(c(ch[[1]]$Cy5[g], ch[[2]]$Cy3[g]))
      ratio     <- exp_mean / ctrl_mean
      cat(sprintf("    %-12s  ctrl=%.2f  exp=%.2f  ratio=%.3f  %s\n",
                  g, ctrl_mean, exp_mean, ratio,
                  ifelse(ratio > 1, "UP ↑", "DOWN ↓")))
    }
  }
  cat("  === KONIEC DIAGNOSTYKI ===\n\n")
  # ─────────────────────────────────────────────────────────────

# ── DIAGNOSTYKA ──────────────────────────────────────────────
  cat("\n  === DIAGNOSTYKA ARM4_EXP ===\n")
  cat("  Kolejność arrayów:\n")
  for (i in seq_along(ch)) {
    cat(sprintf("    ch[[%d]] = %s\n", i, names(ch)[i]))
  }

  # Wczytaj mapowanie sond → symboli z cache GPL
  ann <- tryCatch(readRDS("annotation_cache/GPL1708.rds"), error = function(e) NULL)

  markers <- c("VIM", "ACTA2", "FN1", "COL1A1", "SERPINE1")

  if (!is.null(ann)) {
    cat("\n  Ratio TEMA/ctrl_A per gen markerowy:\n")
    for (g in markers) {
      probe_ids <- ann$CLEAN_ID[ann$SYMBOL == g]
      probe_ids <- probe_ids[probe_ids %in% names(ch[[1]]$Cy3)]
      if (length(probe_ids) == 0) {
        cat(sprintf("    %-12s  brak sondy\n", g)); next
      }
      pid <- probe_ids[1]
      ctrl_mean <- mean(c(ch[[1]]$Cy3[pid], ch[[2]]$Cy5[pid]))
      exp_mean  <- mean(c(ch[[1]]$Cy5[pid], ch[[2]]$Cy3[pid]))
      ratio     <- exp_mean / ctrl_mean
      cat(sprintf("    %-12s  sonda=%-20s  ctrl=%.1f  exp=%.1f  ratio=%.3f  %s\n",
                  g, pid, ctrl_mean, exp_mean, ratio,
                  ifelse(ratio > 1, "UP ↑", "DOWN ↓")))
    }
  } else {
    cat("  !!! Brak cache GPL1708.rds\n")
  }
  cat("  === KONIEC DIAGNOSTYKI ===\n\n")
  # ─────────────────────────────────────────────────────────────

  # Dye-swap: średnia liniowa per pacjent → potem log2
  # GSM2429913: ControlA-Cy3 vs TEMA-Cy5 → exp kanał = Cy5
  # GSM2429914: ControlA-Cy5 vs TEMA-Cy3 → exp kanał = Cy3 (dye-swap)
  # GSM2429915: ControlC-Cy3 vs TEMC-Cy5 → exp kanał = Cy5
  # GSM2429916: ControlC-Cy5 vs TEMC-Cy3 → exp kanał = Cy3 (dye-swap)

  # GSM913: Exp=Cy5 | GSM914: Exp=Cy3
  exp_TEMA <- safe_log2(rowMeans(cbind(ch[[1]]$Cy5, ch[[2]]$Cy3)))

  # GSM915: Exp=Cy5 | GSM916: Exp=Cy3
  exp_TEMC <- safe_log2(rowMeans(cbind(ch[[3]]$Cy5, ch[[4]]$Cy3)))

  # mat_raw_exp do save_prelog2:
  mat_raw_exp <- cbind(
    exp_TEMA = rowMeans(cbind(ch[[1]]$Cy5, ch[[2]]$Cy3)),
    exp_TEMC = rowMeans(cbind(ch[[3]]$Cy5, ch[[4]]$Cy3))
  )
  rownames(mat_raw_exp) <- names(ch[[1]]$Cy3)

  save_prelog2(
    mat      = annotate_agilent(mat_raw_exp, platform_id = "012391"),
    filename = "exp_ARM4_GSE92454_TEMA_TEMC.csv",
    note     = "normexp+quantile, dye-swap mean per patient (linear)"
  )

  mat_out <- cbind(exp_TEMA = exp_TEMA, exp_TEMC = exp_TEMC)
  rownames(mat_out) <- names(ch[[1]]$Cy3)

  final_df <- annotate_agilent(mat_out, platform_id = "012391")
  write.csv(final_df, "processed_data/exp_agilent_ARM4_GSE92454_exp.csv",
            row.names = FALSE)
  cat("    -> Zapisano: processed_data/exp_agilent_ARM4_GSE92454_exp.csv\n")
  cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))
  cat("    -> Waga Stouffera: sqrt(2) =", round(sqrt(2), 4), "\n")
}

# ════════════════════════════════════════════════════════════════
# ARM5_EPI / ARM5_NOEPI — GSE92453 Agilent-014850 dwukanałowy
#
# Pliki HLP podzielone wg nazwy: Epi_HLP* vs NoEpi_HLP*
# Schemat dye-swap per array:
#   *_3-Control_5  → kanał eksperymentalny = Cy3 (próbka w kanale 3=Cy3)
#   *_5-Control_3  → kanał eksperymentalny = Cy5 (próbka w kanale 5=Cy5)
#
# Wynik:
#   exp_agilent_ARM5_GSE92453_epi.csv    — uśredniony wektor Epi
#   exp_agilent_ARM5_GSE92453_noepi.csv  — uśredniony wektor NoEpi
# ════════════════════════════════════════════════════════════════
process_arm5_gse92453_exp <- function() {
  cat("\n--- ARM5_EXP: GSE92453 (Agilent-014850, NoEpi HLP) ---\n")

  dir_92453 <- file.path(base_raw,
    "A_way",
    "Agilent-014850_Whole_Human_Genome_Microarray_4x44K_G4112F_(Probe_Name_version)",
    "Series_GSE92453",
    "data_control_vs_experiment_Series_GSE92453")

  files <- sort(list.files(dir_92453, pattern = "\\.txt\\.gz$",
                           full.names = TRUE, ignore.case = TRUE))

  if (length(files) == 0) {
    cat("    !!! Brak plików GSE92453\n"); return(NULL)
  }

  all_ch    <- read_agilent_batch(files)
  arr_names <- names(all_ch)
  probes    <- names(all_ch[[1]]$Cy3)

  # Wyodrębnij unikalne ID pacjentów NoEpi
  noepi_ids <- unique(
    gsub(".*NoEpi_(HLP[0-9]+)_.*", "\\1",
         arr_names[grepl("NoEpi_HLP", arr_names)])
  )
  cat(paste0("    -> Pacjenci NoEpi (", length(noepi_ids), "): ",
             paste(sort(noepi_ids), collapse = ", "), "\n"))

  # Macierze wynikowe
  noepi_mat  <- matrix(NA_real_, nrow = length(probes), ncol = length(noepi_ids),
                       dimnames = list(probes, sort(noepi_ids)))
  linear_mat <- matrix(NA_real_, nrow = length(probes), ncol = length(noepi_ids),
                       dimnames = list(probes, sort(noepi_ids)))

  for (hlp in sort(noepi_ids)) {
    # _3-Control_5 → próbka w Cy3
    rep1_name <- arr_names[grepl(paste0("NoEpi_", hlp, "(?![0-9]).*_3-Control_5"), arr_names, perl = TRUE)]
    # _5-Control_3 → próbka w Cy5
    rep2_name <- arr_names[grepl(paste0("NoEpi_", hlp, "(?![0-9]).*_5-Control_3"),
                                  arr_names, perl = TRUE)]
    if (length(rep1_name) == 1 && length(rep2_name) == 1) {
      # Średnia liniowa dye-swap → log2
      lin <- rowMeans(cbind(all_ch[[rep1_name]]$Cy3, all_ch[[rep2_name]]$Cy5))
      linear_mat[, hlp] <- lin
      noepi_mat[, hlp]  <- safe_log2(lin)
      cat(paste0("      ", hlp, ": ", rep1_name, " (Cy3) + ",
                 rep2_name, " (Cy5)\n"))
    } else {
      cat(paste0("    !!! Brak pary dye-swap dla: ", hlp, "\n"))
    }
  }

  # save_prelog2 — liniowe wartości przed log2
  save_prelog2(
    mat      = annotate_agilent(linear_mat, platform_id = "014850"),
    filename = "exp_ARM5_GSE92453_NoEpi.csv",
    note     = "normexp+quantile, dye-swap mean per patient (linear), 8 patients"
  )

  # Adnotacja i zapis
  final_noepi <- annotate_agilent(noepi_mat, platform_id = "014850")
  write.csv(final_noepi,
            "processed_data/exp_agilent_ARM5_GSE92453_noepi.csv",
            row.names = FALSE)
  cat(paste0("    -> Zapisano: processed_data/exp_agilent_ARM5_92453_noepi.csv\n"))
  cat(paste0("    -> Kolumny: ", paste(colnames(final_noepi), collapse = ", "), "\n"))
  cat("    -> Waga Stouffera: sqrt(8) =", round(sqrt(8), 4), "\n")
}


# ════════════════════════════════════════════════════════════════
# ARM6_E0 — E-MTAB-7793 Affymetrix PrimeView U219
#
# Ten sam katalog co ARM6 kontrolny.
# CEL pliki E0 = baseline (dzień 0 ekspozycji na PDF).
# Nazwy plików: KRA_U219_C*, KRA_U219_G* (spoza data_experiment_E-MTAB-7793/)
#
# UWAGA: Zweryfikuj metadanymi E-MTAB-7793 które pliki CEL
# odpowiadają E0 vs E10. Poniżej założenie że pliki NIE w
# podkatalogu data_experiment_E-MTAB-7793 to E0.
# ════════════════════════════════════════════════════════════════
process_arm6_emtab7793_e0 <- function() {
  cat("\n--- ARM6_E0: E-MTAB-7793 (Affymetrix U219, baseline E0) ---\n")
  dir_exp <- file.path(base_raw,
      "A_way",
      "Affymetrix_PrimeView_Human_Genome_U219_array_plate",
      "E-MTAB-7793",
      "data_experiment_E-MTAB-7793")  # ← tylko podkatalog eksperymentalny

  f_e0 <- list.files(dir_exp, pattern = "\\.CEL(\\.gz)?$",
                     recursive = FALSE, full.names = TRUE, ignore.case = TRUE)
  if (length(f_e0) == 0) {
    cat("    !!! Brak plików CEL E0 bezpośrednio w:", dir_7793, "\n")
    cat("    -> Sprawdź metadane E-MTAB-7793 które pliki = E0\n")
    return(NULL)
  }
  cat(paste0("    -> Znaleziono ", length(f_e0), " plików CEL (E0):\n"))
  for (f in f_e0) cat(paste0("       ", basename(f), "\n"))
  tryCatch({
    raw_data <- oligo::read.celfiles(f_e0, verbose = FALSE)
    eset     <- oligo::rma(raw_data)
    expr_mat <- Biobase::exprs(eset)
    colnames(expr_mat) <- gsub("\\.CEL(\\.gz)?$", "", basename(f_e0), ignore.case = TRUE)
    final_df <- annotate_affy(expr_mat, "affy_A")

    save_prelog2(
        mat      = {tmp <- final_df; tmp[, -1] <- 2^tmp[, -1]; tmp},
        filename = "exp_ARM6_E-MTAB-7793_E0.csv",
        note     = "RMA linear intensities (2^RMA), gene symbols"
    )

    write.csv(final_df, "processed_data/exp_affy_ARM6_E-MTAB-7793_E0.csv", row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_affy_ARM6_E-MTAB-7793_E0.csv\n")
    cat(paste0("    -> Kolumny: ",
               paste(colnames(final_df), collapse = ", "), "\n"))
  }, error = function(e) cat(paste0("    !!! BŁĄD ARM6_E0: ", e$message, "\n")))
}

# ════════════════════════════════════════════════════════════════
# ARM7_STR — GSE146955 RNA-seq, próbki STR (mechaniczne rozciąganie)
#
# Ten sam pipeline co ARM7 kontrolny.
# Plik counts: counts_arm7_exp_str.txt (już zmapowany w strukturze)
# Próbki: SRR11305068–SRR11305071 (z data_experiment_GSE146955/counts/)
# n_bio = 4  waga = √4 = 2.0
# ════════════════════════════════════════════════════════════════
process_arm7_rnaseq_str <- function(
    counts_file = NULL,
    n_bio       = 4,
    min_cpm     = 1,
    min_samples = 4
) {
  cat("\n--- ARM7_STR: GSE146955 RNA-seq (STR, mechaniczne rozciąganie) ---\n")
  cat(paste0("    n_bio = ", n_bio, "  →  waga Stouffera = √", n_bio,
             " = ", round(sqrt(n_bio), 4), "\n"))

  if (is.null(counts_file)) {
    candidate <- file.path(base_raw, "B_way",
                           "Illumina_HiSeq_2500_(Homo_sapiens)",
                           "data_experiment_GSE146955", "counts",
                           "counts_arm7_exp_str.txt")
    if (file.exists(candidate)) counts_file <- candidate
  }

  if (is.null(counts_file) || !file.exists(counts_file)) {
    cat("    !!! Nie znaleziono counts_arm7_exp_str.txt\n")
    cat(paste0("    Szukano: ", candidate, "\n"))
    return(NULL)
  }
  cat(paste0("    -> Wczytuję: ", counts_file, "\n"))

  tryCatch({
    raw <- read.table(counts_file, header = TRUE, sep = "\t",
                      comment.char = "#", stringsAsFactors = FALSE,
                      check.names = FALSE)

    count_cols <- grep("\\.bam$", colnames(raw), value = TRUE)
    if (length(count_cols) == 0) {
      len_idx    <- which(colnames(raw) == "Length")
      count_cols <- colnames(raw)[(len_idx + 1):ncol(raw)]
    }

    gene_ids   <- raw$Geneid
    counts_mat <- as.matrix(raw[, count_cols, drop = FALSE])
    rownames(counts_mat) <- gene_ids
    colnames(counts_mat) <- gsub("^.*/|bam/|\\.bam$", "",
                                 colnames(counts_mat))

    cat(paste0("    -> Wczytano: ", nrow(counts_mat), " genów × ",
               ncol(counts_mat), " próbek\n"))
    cat(paste0("    -> Próbki: ",
               paste(colnames(counts_mat), collapse = ", "), "\n"))

    # Filtr CPM
    lib_sizes  <- colSums(counts_mat)
    cpm_mat    <- sweep(counts_mat, 2, lib_sizes / 1e6, FUN = "/")
    keep       <- rowSums(cpm_mat >= min_cpm) >= min_samples
    counts_flt <- counts_mat[keep, , drop = FALSE]
    cat(paste0("    -> Po filtrze CPM: ", sum(keep), " / ",
               nrow(counts_mat), " genów\n"))

    # log2(CPM + 1)
    cpm_flt  <- sweep(counts_flt, 2, lib_sizes / 1e6, FUN = "/")

    # Buduj cpm_df dla save_prelog2 (analogicznie jak ARM7 kontrolny)
    {
      clean_ids_cpm <- gsub("\\.[0-9]+$", "", rownames(cpm_flt))
      sym_map_cpm   <- tryCatch(
        mapIds(org.Hs.eg.db, keys = clean_ids_cpm, column = "SYMBOL",
               keytype = "ENSEMBL", multiVals = "first"),
        error = function(e) setNames(clean_ids_cpm, clean_ids_cpm)
      )
      cpm_df        <- as.data.frame(round(cpm_flt, 4))
      cpm_df$SYMBOL <- as.character(sym_map_cpm[clean_ids_cpm])
      cpm_df        <- cpm_df[!is.na(cpm_df$SYMBOL) & cpm_df$SYMBOL != "" &
                                 cpm_df$SYMBOL != "NA", ]
      data_cols_cpm          <- setdiff(colnames(cpm_df), "SYMBOL")
      cpm_df$ProbeBrightness <- rowMeans(cpm_df[, data_cols_cpm, drop = FALSE])
      cpm_df <- cpm_df[order(cpm_df$SYMBOL, -cpm_df$ProbeBrightness), ]
      cpm_df <- cpm_df[!duplicated(cpm_df$SYMBOL), ]
      cpm_df$SYMBOL <- unify_gene_symbols(cpm_df$SYMBOL)
      cpm_df <- cpm_df[!is.na(cpm_df$SYMBOL) & !duplicated(cpm_df$SYMBOL),
                       c("SYMBOL", data_cols_cpm)]
      save_prelog2(cpm_df, "exp_ARM7_GSE146955_STR.csv", "CPM (pre log2(CPM+1))")
    }

    log2cpm  <- log2(cpm_flt + 1)

    # Mapowanie ENSEMBL → SYMBOL
    clean_ids <- gsub("\\.[0-9]+$", "", rownames(log2cpm))
    cat("    -> Mapowanie ENSEMBL → SYMBOL...\n")
    sym_map <- tryCatch(
      mapIds(org.Hs.eg.db, keys = clean_ids, column = "SYMBOL",
             keytype = "ENSEMBL", multiVals = "first"),
      error = function(e) NULL
    )

    if (is.null(sym_map) || sum(!is.na(sym_map)) < 0.5 * length(clean_ids)) {
      cat("    -> Fallback: biomaRt...\n")
      mart <- get_mart()
      if (!is.null(mart)) {
        bm_res <- tryCatch(
          biomaRt::getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
                         filters = "ensembl_gene_id",
                         values  = unique(clean_ids), mart = mart),
          error = function(e) NULL
        )
        if (!is.null(bm_res) && nrow(bm_res) > 0) {
          bm_map  <- setNames(bm_res$external_gene_name, bm_res$ensembl_gene_id)
          sym_map <- bm_map[clean_ids]
          names(sym_map) <- clean_ids
        }
      }
    }

    if (is.null(sym_map))
      sym_map <- setNames(clean_ids, clean_ids)

    # Złożenie + deduplikacja
    res_df        <- as.data.frame(log2cpm)
    res_df$SYMBOL <- as.character(sym_map[clean_ids])
    res_df        <- res_df[!is.na(res_df$SYMBOL) & res_df$SYMBOL != "" &
                              res_df$SYMBOL != "NA", ]

    data_cols             <- setdiff(colnames(res_df), "SYMBOL")
    res_df$ProbeBrightness <- rowMeans(res_df[, data_cols, drop = FALSE])
    res_df                <- res_df[order(res_df$SYMBOL, -res_df$ProbeBrightness), ]
    final_df              <- res_df[!duplicated(res_df$SYMBOL), ]
    final_df              <- final_df[, c("SYMBOL", data_cols)]

    final_df$SYMBOL <- unify_gene_symbols(final_df$SYMBOL)
    final_df        <- final_df[!is.na(final_df$SYMBOL), ]
    final_df        <- final_df[!duplicated(final_df$SYMBOL), ]

    cat(paste0("    -> Po deduplikacji: ", nrow(final_df), " genów\n"))

    write.csv(final_df, "processed_data/exp_rnaseq_ARM7_STR.csv",
              row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_rnaseq_ARM7_STR.csv\n")
    cat(paste0("    -> Kolumny: ",
               paste(colnames(final_df), collapse = ", "), "\n"))
    cat(paste0("    -> Waga Stouffera: sqrt(", n_bio, ") = ",
               round(sqrt(n_bio), 4), "\n"))

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM7_STR: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# ARM1_EXP — E-MTAB-7485 Affymetrix PrimeView U219
#
# Pliki CEL z data_experiment_E-MTAB-7485 = HPMC traktowane PDF
# Pipeline identyczny z ARM1 kontrolnym
# n_bio = 5  waga = √5
# ════════════════════════════════════════════════════════════════
process_arm1_emtab7485_exp <- function() {
  cat("\n--- ARM1_EXP: E-MTAB-7485 (Affymetrix U219, PDF treated) ---\n")

  dir_exp <- file.path(base_raw,
    "A_way",
    "Affymetrix_PrimeView_Human_Genome_U219_array_plate",
    "E-MTAB-7485",
    "data_experiment_E-MTAB-7485")

  f_affy <- list.files(dir_exp, pattern = "\\.CEL(\\.gz)?$",
                       recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

  if (length(f_affy) == 0) {
    cat("    !!! Brak plików CEL w data_experiment_E-MTAB-7485\n"); return(NULL)
  }
  cat(paste0("    Znaleziono ", length(f_affy), " plików CEL\n"))

  tryCatch({
    raw_data <- oligo::read.celfiles(f_affy, verbose = FALSE)
    eset     <- oligo::rma(raw_data)
    expr_mat <- Biobase::exprs(eset)
    colnames(expr_mat) <- gsub("\\.CEL(\\.gz)?$", "", basename(f_affy),
                               ignore.case = TRUE)

    cat(paste0("    -> Po RMA: ", nrow(expr_mat), " probsetów\n"))

    # ARM1_EXP — to samo
    final_df <- annotate_affy(expr_mat, "affy_A")
    save_prelog2(
        mat      = {tmp <- final_df; tmp[, -1] <- 2^as.matrix(tmp[, -1]); tmp},
        filename = "exp_ARM1_E-MTAB-7485_PDF.csv",
        note     = "RMA linear intensities (2^RMA), gene symbols"
    )
    write.csv(final_df, "processed_data/exp_affy_ARM1_E-MTAB-7485_exp.csv", row.names = FALSE)
    cat("    -> Zapisano: processed_data/exp_affy_ARM1_E-MTAB-7485_exp.csv\n")
    cat(paste0("    -> Kolumny: ", paste(colnames(final_df), collapse = ", "), "\n"))
    cat("    -> Waga Stouffera: sqrt(5) =", round(sqrt(5), 4), "\n")

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM1_EXP: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# ARM9 — GSE248762 Illumina NovaSeq 6000 (RNA-seq)
#
# Trzy grupy biologiczne z różnym czasem i stanem dializy:
#   SV       = Short Vintage (krótki czas dializy, brak UF)
#   LV_NOT_UF = Long Vintage, bez ultrafiltracji (kompensowana dializą)
#   LV_UF    = Long Vintage, z ultrafiltracją (zaawansowana fibroza)
#
# Pipeline:
#   1. Sprawdź GEO czy są processed counts czy tylko fastq
#   2. Jeśli counts → analogicznie jak ARM7
#   3. Jeśli fastq → wyświetl instrukcję alignmentu (HISAT2 + featureCounts)
#
# Katalog docelowy (stwórz przed uruchomieniem):
#   sequencing_and_array/DEG_HPMC_sequencing_and_array_data_raw/
#   A_way/Illumina_NovaSeq_6000_(Homo_sapiens)/Series_GSE248762/
# ════════════════════════════════════════════════════════════════

# Helper: sprawdź i pobierz metadane GSE248762 z GEO
check_gse248762_format <- function() {
  cat("\n--- Sprawdzam dostępne pliki GSE248762 na GEO ---\n")

  gse_url <- "https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248762&targ=self&form=text&view=quick"

  soft_text <- tryCatch({
    con  <- url(gse_url)
    txt  <- readLines(con, warn = FALSE)
    close(con)
    txt
  }, error = function(e) {
    cat(paste0("    !!! Nie można pobrać metadanych GEO: ", e$message, "\n"))
    NULL
  })

  if (is.null(soft_text)) return(invisible(NULL))

  # Szukaj linii z suplementami
  suppl_lines <- grep("supplementary_file|_supp_", soft_text,
                      ignore.case = TRUE, value = TRUE)
  cat(paste0("    -> Znaleziono ", length(suppl_lines),
             " linii z plikami suplementarnymi:\n"))
  for (l in head(suppl_lines, 20)) cat(paste0("       ", l, "\n"))

  # Rozpoznaj format
  has_counts <- any(grepl("count|counts|htseq|featurecount",
                           suppl_lines, ignore.case = TRUE))
  has_matrix <- any(grepl("matrix|normalized|expression",
                           suppl_lines, ignore.case = TRUE))
  has_fastq  <- any(grepl("\\.fastq|\\.fq|\\.sra",
                           suppl_lines, ignore.case = TRUE))

  cat("\n    === PODSUMOWANIE FORMATU ===\n")
  cat(paste0("    Counts (featureCounts/HTSeq): ", has_counts, "\n"))
  cat(paste0("    Przetworzona macierz:          ", has_matrix, "\n"))
  cat(paste0("    Surowe fastq/SRA:              ", has_fastq, "\n"))

  if (has_counts || has_matrix) {
    cat("\n    -> MOŻNA użyć processed data (bez alignmentu)\n")
    cat("    -> Pobierz pliki suplementarne i umieść w:\n")
    cat(paste0("       ", file.path(base_raw, "A_way",
               "Illumina_NovaSeq_6000_(Homo_sapiens)",
               "Series_GSE248762"), "\n"))
  } else if (has_fastq) {
    cat("\n    -> Tylko surowe fastq — wymagany alignment\n")
    cat("    -> Użyj pipeline analogicznego do arm7_pipeline.sh\n")
    cat("    -> Pobierz SRA IDs z GEO i uruchom:\n")
    cat("       fasterq-dump SRR* && hisat2 | featureCounts\n")
  } else {
    cat("\n    -> Format nierozpoznany — sprawdź ręcznie:\n")
    cat("       https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE248762\n")
  }

  return(invisible(list(has_counts = has_counts,
                        has_matrix = has_matrix,
                        has_fastq  = has_fastq)))
}


# Główna funkcja ARM9 — wywołuje odpowiedni wariant po rozpoznaniu formatu
process_arm9_gse248762 <- function(
    counts_file = NULL,   # ścieżka do pliku counts (NULL = autodetekcja)
    metadata_file = NULL, # ścieżka do pliku z metadanymi próbek (SV/LV_NOT_UF/LV_UF)
    min_cpm     = 1,
    min_samples = 2
) {
  cat("\n--- ARM9: GSE248762 (Illumina NovaSeq 6000, PDF peritoneal) ---\n")

  # Katalog docelowy
  dir_arm9 <- file.path(base_raw, "A_way",
                        "Illumina_NovaSeq_6000_(Homo_sapiens)",
                        "Series_GSE248762")

  # ── 1. Autodetekcja pliku counts ────────────────────────────
  if (is.null(counts_file)) {
    candidates <- c(
      file.path(dir_arm9, "counts", "counts_arm9.txt"),
      file.path(dir_arm9, "counts_arm9.txt"),
      list.files(dir_arm9, pattern = "count.*\\.txt$",
                 recursive = TRUE, full.names = TRUE, ignore.case = TRUE)
    )
    # Sprawdź też czy jest przetworzona macierz
    matrix_candidates <- list.files(dir_arm9,
                                    pattern = "matrix|normalized|expression",
                                    recursive = TRUE, full.names = TRUE,
                                    ignore.case = TRUE)
    matrix_candidates <- c(matrix_candidates,
                            list.files(dir_arm9, pattern = "\\.txt\\.gz$",
                                       recursive = TRUE, full.names = TRUE))

    for (c in candidates) {
      if (file.exists(c)) { counts_file <- c; break }
    }
  }

  if (is.null(counts_file) || !file.exists(counts_file)) {
    cat("    !!! Brak pliku counts dla ARM9\n")
    cat("    -> Sprawdzam co jest dostępne w katalogu...\n")

    available <- list.files(dir_arm9, recursive = TRUE, full.names = FALSE)
    if (length(available) > 0) {
      cat(paste0("    -> Znalezione pliki:\n"))
      for (f in available) cat(paste0("       ", f, "\n"))
    } else {
      cat("    -> Katalog pusty lub nie istnieje:", dir_arm9, "\n")
      cat("    -> Uruchom check_gse248762_format() aby sprawdzić GEO\n")
      cat("    -> Następnie pobierz dane i umieść w:\n")
      cat(paste0("       ", dir_arm9, "/\n"))
    }
    return(invisible(NULL))
  }

  cat(paste0("    -> Wczytuję counts: ", counts_file, "\n"))

  tryCatch({
    raw <- read.table(counts_file, header = TRUE, sep = "\t",
                      comment.char = "#", stringsAsFactors = FALSE,
                      check.names = FALSE)

    count_cols <- grep("\\.bam$", colnames(raw), value = TRUE)
    if (length(count_cols) == 0) {
      len_idx    <- which(colnames(raw) == "Length")
      count_cols <- colnames(raw)[(len_idx + 1):ncol(raw)]
    }

    gene_ids   <- raw$Geneid
    counts_mat <- as.matrix(raw[, count_cols, drop = FALSE])
    rownames(counts_mat) <- gene_ids
    colnames(counts_mat) <- gsub("^.*/|bam/|\\.bam$", "",
                                 colnames(counts_mat))

    cat(paste0("    -> Wczytano: ", nrow(counts_mat), " genów × ",
               ncol(counts_mat), " próbek\n"))
    cat(paste0("    -> Próbki: ",
               paste(head(colnames(counts_mat), 10), collapse = ", "),
               if (ncol(counts_mat) > 10) "..." else "", "\n"))

    # ── 2. Wczytanie metadanych próbek ──────────────────────────
    # Oczekiwana struktura: kolumny "sample_id" i "group"
    # gdzie group ∈ {SV, LV_NOT_UF, LV_UF}
    if (!is.null(metadata_file) && file.exists(metadata_file)) {
      meta <- read.table(metadata_file, header = TRUE, sep = "\t",
                         stringsAsFactors = FALSE)
      cat(paste0("    -> Metadane: ", nrow(meta), " próbek\n"))
      cat(paste0("    -> Kolumny: ", paste(colnames(meta), collapse = ", "), "\n"))
    } else {
      cat("    !!! Brak pliku metadanych — próbuję rozpoznać grupy z nazw próbek\n")
      # Automatyczne rozpoznawanie na podstawie nazwy próbki
      sample_names <- colnames(counts_mat)
      sv_idx       <- grep("SV|short.vin|short_vin",  sample_names, ignore.case = TRUE)
      lv_nouf_idx  <- grep("LV.*NOT|LV.*NO.*UF|LVNOTUF|LV_NOT", sample_names, ignore.case = TRUE)
      lv_uf_idx    <- grep("LV.*UF|LVUF",             sample_names, ignore.case = TRUE)
      # Usuń nakładanie się (LV_UF nadpisuje LV_NOT_UF jeśli regex się nakłada)
      lv_uf_idx    <- setdiff(lv_uf_idx, lv_nouf_idx)

      cat(paste0("    -> SV próbki (", length(sv_idx), "):      ",
                 paste(sample_names[sv_idx], collapse = ", "), "\n"))
      cat(paste0("    -> LV_NOT_UF (", length(lv_nouf_idx), "): ",
                 paste(sample_names[lv_nouf_idx], collapse = ", "), "\n"))
      cat(paste0("    -> LV_UF    (", length(lv_uf_idx), "):     ",
                 paste(sample_names[lv_uf_idx], collapse = ", "), "\n"))

      if (length(sv_idx) == 0 && length(lv_nouf_idx) == 0 && length(lv_uf_idx) == 0) {
        cat("    !!! Nie można automatycznie rozpoznać grup\n")
        cat("    -> Dostarcz plik metadanych z kolumnami: sample_id, group\n")
        cat("    -> Gdzie group ∈ {SV, LV_NOT_UF, LV_UF}\n")
        return(invisible(NULL))
      }

      meta <- data.frame(
        sample_id = sample_names,
        group     = ifelse(seq_along(sample_names) %in% sv_idx,      "SV",
                    ifelse(seq_along(sample_names) %in% lv_nouf_idx, "LV_NOT_UF",
                    ifelse(seq_along(sample_names) %in% lv_uf_idx,   "LV_UF", NA))),
        stringsAsFactors = FALSE
      )
      meta <- meta[!is.na(meta$group), ]
    }

    # ── 3. Filtr CPM (wspólny dla wszystkich grup) ───────────────
    lib_sizes  <- colSums(counts_mat)
    cpm_mat    <- sweep(counts_mat, 2, lib_sizes / 1e6, FUN = "/")
    keep       <- rowSums(cpm_mat >= min_cpm) >= min_samples
    counts_flt <- counts_mat[keep, , drop = FALSE]
    cat(paste0("    -> Po filtrze CPM: ", sum(keep), " / ",
               nrow(counts_mat), " genów\n"))

    cpm_flt  <- sweep(counts_flt, 2, lib_sizes / 1e6, FUN = "/")
    log2cpm  <- log2(cpm_flt + 1)

    # ── 4. Mapowanie ENSEMBL → SYMBOL ───────────────────────────
    clean_ids <- gsub("\\.[0-9]+$", "", rownames(log2cpm))
    cat("    -> Mapowanie ENSEMBL → SYMBOL...\n")
    sym_map <- tryCatch(
      mapIds(org.Hs.eg.db, keys = clean_ids, column = "SYMBOL",
             keytype = "ENSEMBL", multiVals = "first"),
      error = function(e) NULL
    )

    if (is.null(sym_map) || sum(!is.na(sym_map)) < 0.5 * length(clean_ids)) {
      cat("    -> Fallback: biomaRt...\n")
      mart <- get_mart()
      if (!is.null(mart)) {
        bm_res <- tryCatch(
          biomaRt::getBM(attributes = c("ensembl_gene_id", "external_gene_name"),
                         filters = "ensembl_gene_id",
                         values  = unique(clean_ids), mart = mart),
          error = function(e) NULL
        )
        if (!is.null(bm_res) && nrow(bm_res) > 0) {
          bm_map  <- setNames(bm_res$external_gene_name, bm_res$ensembl_gene_id)
          sym_map <- bm_map[clean_ids]
          names(sym_map) <- clean_ids
        }
      }
    }

    if (is.null(sym_map)) sym_map <- setNames(clean_ids, clean_ids)

    # ── 5. Złożenie tabeli i unifikacja symboli ──────────────────
    res_df        <- as.data.frame(log2cpm)
    res_df$SYMBOL <- as.character(sym_map[clean_ids])
    res_df        <- res_df[!is.na(res_df$SYMBOL) & res_df$SYMBOL != "" &
                              res_df$SYMBOL != "NA", ]

    data_cols              <- setdiff(colnames(res_df), "SYMBOL")
    res_df$ProbeBrightness <- rowMeans(res_df[, data_cols, drop = FALSE])
    res_df                 <- res_df[order(res_df$SYMBOL, -res_df$ProbeBrightness), ]
    res_df                 <- res_df[!duplicated(res_df$SYMBOL), ]

    res_df$SYMBOL <- unify_gene_symbols(res_df$SYMBOL)
    res_df        <- res_df[!is.na(res_df$SYMBOL) & res_df$SYMBOL != "", ]
    res_df        <- res_df[!duplicated(res_df$SYMBOL), ]

    cat(paste0("    -> Po deduplikacji: ", nrow(res_df), " genów\n"))

    # ── 6. Zapis per grupa ───────────────────────────────────────
    groups <- unique(meta$group)
    for (grp in groups) {
      grp_samples <- meta$sample_id[meta$group == grp]
      grp_samples <- intersect(grp_samples, colnames(res_df))

      if (length(grp_samples) == 0) {
        cat(paste0("    !!! Brak próbek dla grupy: ", grp, "\n"))
        next
      }

      grp_df   <- res_df[, c("SYMBOL", grp_samples), drop = FALSE]
      n_bio    <- length(grp_samples)
      out_name <- paste0("processed_data/exp_rnaseq_ARM9_", grp, ".csv")

      write.csv(grp_df, out_name, row.names = FALSE)
      cat(paste0("    -> Zapisano [", grp, "]: ", nrow(grp_df),
                 " genów × ", n_bio, " próbek\n"))
      cat(paste0("       Plik: ", out_name, "\n"))
      cat(paste0("       Waga Stouffera: sqrt(", n_bio, ") = ",
                 round(sqrt(n_bio), 4), "\n"))
    }

  }, error = function(e) cat(paste0("    !!! BŁĄD ARM9: ", e$message, "\n")))
}


# ════════════════════════════════════════════════════════════════
# URUCHOMIENIE — dane eksperymentalne
# ════════════════════════════════════════════════════════════════

cat("\n\n========================================================\n")
cat("  PRZETWARZANIE DANYCH EKSPERYMENTALNYCH\n")
cat("========================================================\n")

# ARM8 TGF (Kawka)
process_arm8_kawka_tgf()

# ARM3 TGF (GSE121372 — ten sam plik SOFT co kontrolny)
process_arm3_gse121372_tgf()

# ARM4 eksperymentalne — TEMA/TEMC (GSE92454)
process_arm4_gse92454_exp()

# ARM5 eksperymentalne — Epi/NoEpi HLP (GSE92453)
process_arm5_gse92453_exp()

# ARM6 E0 — baseline PDF (E-MTAB-7793)
process_arm6_emtab7793_e0()

# ARM7 STR — mechaniczne rozciąganie (GSE146955)
process_arm7_rnaseq_str()

# ARM1 EXP — PDF treated (E-MTAB-7485)
process_arm1_emtab7485_exp()

# ARM9 — GSE248762 NovaSeq (najpierw sprawdź format!)
cat("\n--- ARM9: GSE248762 ---\n")
cat("KROK 1: Uruchom check_gse248762_format() aby sprawdzić GEO\n")
cat("KROK 2: Pobierz pliki i umieść w:\n")
cat(paste0("        ", file.path(base_raw, "A_way",
           "Illumina_NovaSeq_6000_(Homo_sapiens)",
           "Series_GSE248762"), "\n"))
cat("KROK 3: Uruchom process_arm9_gse248762()\n")
cat("        Opcjonalnie dostarcz metadata_file z kolumnami: sample_id, group\n")
cat("        (group ∈ {SV, LV_NOT_UF, LV_UF})\n\n")

# check_gse248762_format()
# process_arm9_gse248762()

cat("\n--- KONIEC: przetwarzanie danych eksperymentalnych zakończone ---\n")

# ARM 9 DESCRIPTION METHODOLOGY
# Methods: Processing of scRNA-seq Data (GSE248762)

# Data Acquisition and Pre-processing
# Raw count matrices for the GSE248762 dataset, generated via the 10x Genomics Chromium platform (Illumina NovaSeq 6000), were retrieved from the NCBI Gene Expression Omnibus (GEO). The dataset comprised 16 peritoneal dialysis (PD) effluent samples categorized into three clinical groups: Short Vintage (SV, n=6), Long Vintage without Ultrafiltration Failure (LV_NOT_UF, n=6), and Long Vintage with Ultrafiltration Failure (LV_UF, n=4).

# Pseudobulk Transformation
# To enable a comparative meta-analysis with bulk transcriptomic datasets (Microarrays and Bulk RNA-seq), a pseudobulk aggregation strategy was employed. For each biological sample, raw UMI (Unique Molecular Identifier) counts were aggregated across all captured cells by calculating the feature-wise sum of the sparse count matrices. This process effectively collapsed the single-cell resolution into patient-level expression profiles, preserving the total transcriptional output of the peritoneal cell population while reducing the sparsity inherent in single-cell data.

# Normalization and Gene Symbol Mapping
# The resulting pseudobulk matrices were filtered to remove features with zero expression across all samples. Gene identifiers were mapped to official HGNC Symbols. In cases where multiple Ensembl IDs mapped to a single Gene Symbol, counts were summed to represent the total transcriptional activity of the locus. To account for differences in sequencing depth (ranging from 26M to 135M reads per sample), data were normalized using the CPM (Counts Per Million) method and subsequently log2-transformed with a prior count of 1 (log2​(CPM+1)). All bioinformatical processing was performed in R (v4.x) using the Matrix and dplyr libraries.
#
# Model A — komórki bezpośrednio z efluenetu (in vivo, od pacjentów):
#
# GRUPA 1 — wczesna/łagodna fibroza: ARM5_NOEPI
# GRUPA 2 — zaawansowana fibroza: ARM5_EPI
#
# Model B — komórki omentum na płytce zalane PDF (ex vivo/in vitro):
#
# GRUPA 3 — PDF treated: ARM6_E0, ARM1_EXP
#
# Model C — stymulacja cytokinami (in vitro):
#
# GRUPA 4 — TGF-β1: ARM8_TGF, ARM3_TGF
# GRUPA 5 — TGF+IL: ARM4_EXP
#
# Model D — stymulacja mechaniczna (in vitro):
#
# GRUPA 6 — rozciąganie: ARM7_STR


cat("\n--- Składanie plików export_raw/ → Excel ---\n")
if (file.exists("build_export_xlsx.py")) {
  exit_code <- system("python build_export_xlsx.py")
  if (exit_code == 0) {
    cat("    -> export/control_prelog2.xlsx\n")
    cat("    -> export/experimental_prelog2.xlsx\n")
  } else {
    cat("    !!! build_export_xlsx.py zakończył się błędem (kod:", exit_code, ")\n")
    cat("    -> Dane surowe są w export_raw/ — uruchom Python ręcznie\n")
  }
} else {
  cat("    !!! Brak build_export_xlsx.py — uruchom go ręcznie\n")
}


pkgs_to_check <- c(
  "oligo", "limma", "affy", "Biobase",
  "AnnotationDbi", "biomaRt",
  "org.Hs.eg.db", "pd.hg.u219", "hgu219.db",
  "BiocParallel", "preprocessCore",
  "readxl", "readr", "dplyr", "tidyr",
  "ggplot2", "ggrepel", "patchwork",
  "factoextra", "RColorBrewer"
)

## installed.packages() czyta bezpośrednio z dysku — nie wymaga library()
inst <- as.data.frame(installed.packages()[, c("Version", "LibPath")],
                      stringsAsFactors = FALSE)

pkg_df <- data.frame(
  Package = pkgs_to_check,
  Version = ifelse(pkgs_to_check %in% rownames(inst),
                   inst[pkgs_to_check, "Version"],
                   "NOT INSTALLED"),
  LibPath = ifelse(pkgs_to_check %in% rownames(inst),
                   inst[pkgs_to_check, "LibPath"],
                   NA),
  stringsAsFactors = FALSE
)

cat("\n================================================================================\n")
cat("  WERSJE PAKIETÓW\n")
cat("================================================================================\n")
cat(sprintf("  R version:   %s\n", R.version.string))
cat(sprintf("  Platform:    %s\n", R.version$platform))
cat(sprintf("  BiocManager: %s\n\n",
            ifelse("BiocManager" %in% rownames(inst),
                   inst["BiocManager", "Version"], "not installed")))
cat(sprintf("  %-25s %-15s\n", "Package", "Version"))
cat("  ", strrep("-", 42), "\n")
for (i in seq_len(nrow(pkg_df))) {
  cat(sprintf("  %-25s %s\n", pkg_df$Package[i], pkg_df$Version[i]))
}
cat("================================================================================\n")

dir.create("QC_output", showWarnings = FALSE)
write.csv(pkg_df, "QC_output/package_versions.csv", row.names = FALSE)
cat("  Zapisano: QC_output/package_versions.csv\n")


# ── Walidacja metody normalizacji ───────────────
dir_92454 <- file.path(base_raw,
  "A_way",
  "Agilent-012391_Whole_Human_Genome_Oligo_Microarray_G4112A_(Probe_Name_version)",
  "Series_GSE92454",
  "data_control_vs_experiment_Series_GSE92454")
dir_92453 <- file.path(base_raw,
  "A_way",
  "Agilent-014850_Whole_Human_Genome_Microarray_4x44K_G4112F_(Probe_Name_version)",
  "Series_GSE92453",
  "data_control_vs_experiment_Series_GSE92453")
dir_6351 <- file.path(base_raw,
  "B_way",
  "Agilent-072363_SurePrint_G3_Human_GE_v3_8x60K_Microarray_039494_[Probe_Name_Version]",
  "E-MTAB-6351",
  "data_control_E-MTAB-6351")

files_arm4 <- sort(list.files(dir_92454, pattern = "\\.txt\\.gz$",
                               full.names = TRUE))
files_arm5 <- sort(list.files(dir_92453, pattern = "\\.txt\\.gz$",
                               full.names = TRUE))
files_arm2 <- list.files(dir_6351, pattern = "NM.*\\.txt$",
                          recursive = TRUE, full.names = TRUE, ignore.case = TRUE)

validate_expression_filter_perchannel(files_arm4, arm_name = "GSE92454")
validate_expression_filter_perchannel(files_arm5, arm_name = "GSE92453")
validate_expression_filter_perchannel(files_arm2, arm_name = "E-MTAB-6351")

