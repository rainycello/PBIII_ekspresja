# ============================================================
# qc_etap1.R ; kontrola jakości danych (formularz, pkt 7, wiersz „Kontrola jakości danych”)
#
# Dla KAŻDEGO zbioru osobno, przed normalizacją i po niej:
#   1. histogram intensywności (wszystkie wartości zbioru)
#   2. wykres gęstości (linia = próbka)
#   3. boxploty (pudełko = próbka)
#   4. RLE (relative log expression: wartość - mediana genu w zbiorze) ; spójność ekspresji
#   (DODATKI = TRUE: 5. mapy korelacji Spearmana + tabela metryk „przed → po”)
# Filtry platformowe:
#   5. filtr wartości p detekcji (Illumina: GSE87295 z IDAT, GSE121372 z SOFT)
#   6. próg sygnału po korekcji tła normexp (Agilent: > 10 w ≥ 1 kanale/próbce)
# Wszystkie zbiory razem:
#   7. PCA przed korektą efektu partii i po niej (sva::ComBat w obrębie typu komórek)
#      (DODATKI = TRUE: dodatkowo panel z-score i miara sylwetki)
#
# WYŁĄCZNIE KONTROLE: macierze/kanały/biblioteki próbek kontrolnych (GSE92454: tylko kanał
# kontrolny każdej macierzy; GSE92453: tylko macierze C1-C4, bez macierzy HLP).
# Zbiory: analiza główna + walidacja ex vivo + analizy wrażliwości (oznaczone).
# E-MEXP-167 („±”) i Kawka ; poza QC.
#
# Uruchamianie (po main_eksperymentalny_bez_duplikatow.R i endothelium_arms.R):
#   LANG=C.UTF-8 Rscript qc_etap1.R
# Wynik: etap1_QC_v2/
# ============================================================
Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
suppressPackageStartupMessages(library(limma))
set.seed(1)

base_raw <- "sequencing_and_array/DEG_HPMC_sequencing_and_array_data_raw"
raw_dir  <- function(...) file.path(base_raw, ...)
OUT <- "stage1_QC"; dir.create(OUT, showWarnings = FALSE)
# Próbki wykluczone po QC (z uzasadnieniem) ; na wykresach QC zostają, ale są oznaczone
WYKLUCZONE <- list(
  ARM11 = c(GSM3231495 = "20.3% of reads assigned to genes (others 36.5-55.5%); outlier in RLE and correlation")
)
HL <- character(0); HL_EXCL <- character(0)    # próbki wyróżniane na bieżących wykresach
DODATKI <- FALSE   # TRUE = mapy korelacji, tabela metryk przed/po, PCA na z-score, sylwetka (poza formularzem)

qc_pdf <- function(file, width, height) {
  if (capabilities("cairo")) grDevices::cairo_pdf(file, width = width, height = height, onefile = TRUE)
  else grDevices::pdf(file, width = width, height = height)
}

# ════════════════════════════════════════════════════════════════
# MANIFEST
# rola: glowna | walidacja_exvivo | wrazliwosc
# plik „po normalizacji”: najpierw processed_data_eksp/ (wersja bez duplikatów,
# GSE92453 = 4 dawców C1-C4, GSE146955 = 2 dawców), potem processed_data/
# ════════════════════════════════════════════════════════════════
manifest <- read.table(text = "
arm    dataset      cell_type platform            rola              file
ARM1   E-MTAB-7485  HPMC      Affy_HG-U219        glowna            exp_affy_A.csv
ARM2   E-MTAB-6351  HPMC      Agilent_072363      glowna            exp_agilent_B_6351.csv
ARM3   GSE121372    HPMC      Illumina_HumanRef8  glowna            exp_illumina_GSE121372.csv
ARM5   GSE92453     HPMC      Agilent_014850      glowna            exp_agilent_ARM5_GSE92453.csv
ARM7   GSE146955    HPMC      RNAseq_HiSeq2500    glowna            exp_rnaseq_ARM7.csv
ARM10  GSE87295     HUVEC     Illumina_HT12v4     glowna            exp_illumina_ARM10_GSE87295.csv
ARM11  GSE116428    HUVEC     RNAseq_HiSeq2000    glowna            exp_rnaseq_ARM11_GSE116428.csv
ARM13  GSE219078    HDMEC     RNAseq              glowna            exp_rnaseq_ARM13_GSE219078.csv
ARM12  E-MEXP-455   BEC       Affy_HG-U133A       walidacja_exvivo  exp_affy_ARM12_E-MEXP-455.csv
ARM4   GSE92454     HPMC      Agilent_012391      wrazliwosc        exp_agilent_ARM4_GSE92454.csv
ARM6   E-MTAB-7793  HPMC      Affy_HG-U219        wrazliwosc        exp_affy_ARM6_E-MTAB-7793.csv
", header = TRUE, stringsAsFactors = FALSE)

role_en <- function(r) c(glowna = "main analysis", walidacja_exvivo = "ex vivo validation",
                          wrazliwosc = "sensitivity analysis only")[r]
pick_file <- function(f) {
  for (d in c("processed_data_eksp", "processed_data")) if (file.exists(file.path(d, f))) return(file.path(d, f))
  NA_character_
}
manifest$path <- vapply(manifest$file, pick_file, "")
if (any(is.na(manifest$path))) {
  cat("!!! Brak przetworzonych plików (zbiory pominięte):\n")
  print(manifest[is.na(manifest$path), c("arm", "dataset", "file")], row.names = FALSE)
}
manifest <- manifest[!is.na(manifest$path), ]

read_processed <- function(f) {
  df <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  m <- as.matrix(df[, -1, drop = FALSE]); rownames(m) <- df[[1]]
  if (max(m, na.rm = TRUE) > 100) m <- log2(pmax(m, 0) + 1)    # plik w skali liniowej → log2
  m
}

# ════════════════════════════════════════════════════════════════
# DANE PRZED I PO NORMALIZACJI ; TE SAME CECHY, TE SAME PRÓBKI
#
# „Przed” i „po” są liczone tutaj z tych samych plików surowych i na tym samym
# poziomie (sonda / zestaw sond / gen RNA-seq; macierz / kanał / biblioteka).
# Różnią się wyłącznie krokiem normalizacji, więc wykresy są wprost porównywalne.
# Adnotacja do genów i uśrednianie powtórzeń jednego dawcy to osobne, późniejsze
# kroki ; nie wchodzą do tego porównania (pliki genowe służą tylko do PCA).
#
#   Affymetrix: przed = oligo::rma(background = FALSE, normalize = FALSE)
#               (samo podsumowanie median polish), po = oligo::rma() ; te same zestawy sond
#   Agilent:    przed = log2 surowego sygnału sondy, po = log2(normexp + kwantyle)
#               osobno dla kanałów ; te same sondy (bez sond kontrolnych), te same kanały
#   Illumina:   przed = log2 surowego sygnału sond regularnych (IDAT),
#               po = limma::neqc (offset 16) ; te same sondy
#   RNA-seq:    przed = log2(zliczenia + 1), po = log2(CPM + 1) ; te same geny
#               (filtr CPM ≥ 1 w ≥ połowie bibliotek, jak w przetwarzaniu), te same biblioteki
# ════════════════════════════════════════════════════════════════
base_endo <- "."
log2p <- function(x) log2(pmax(x, 1))

# E-MEXP-455: tabele punktów ArrayExpress → macierz 712 x 712 (jak w endothelium_arms.R)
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
  m <- vapply(files, read_ae_celtable, numeric(712 * 712)); colnames(m) <- sample_names
  pdat <- Biobase::AnnotatedDataFrame(data.frame(row.names = sample_names, index = seq_along(sample_names)))
  methods::new("ExpressionFeatureSet", assayData = Biobase::assayDataNew(exprs = m), phenoData = pdat, annotation = pkg)
}

pair_affy <- function(raw, names) {
  pre  <- Biobase::exprs(oligo::rma(raw, background = FALSE, normalize = FALSE))
  post <- Biobase::exprs(oligo::rma(raw))
  keep <- !grepl("^AFFX", rownames(post))
  colnames(pre) <- colnames(post) <- names
  list(pre = pre[keep, , drop = FALSE], post = post[keep, , drop = FALSE], type = "affy",
       poziom = "probe set, array")
}
pair_affy_cel <- function(dir) {
  f <- list.files(dir, "\\.CEL(\\.gz)?$", full.names = TRUE, ignore.case = TRUE)
  pair_affy(oligo::read.celfiles(f, verbose = FALSE),
            sub("\\.CEL(\\.gz)?$", "", basename(f), ignore.case = TRUE))
}
pair_affy_emexp455 <- function() {
  map <- c("E-MEXP-455-raw-data-665374640.txt" = "ID0018_BEC", "E-MEXP-455-raw-data-665374679.txt" = "ID0021_BEC",
           "E-MEXP-455-raw-data-665374741.txt" = "ID0027_BEC", "E-MEXP-455-raw-data-665374809.txt" = "ID0029_BEC")
  files <- file.path(base_endo, "E-MEXP-455", names(map))
  c(pair_affy(build_efs_from_ae(files, unname(map)), unname(map)),
    list(note = "ArrayExpress (MAGE-ML) feature tables rebuilt into the 712x712 cell grid"))
}

# ctrl_ch: dla macierzy dwukanałowych wektor "G"/"R"/"GR" (na plik) ; które kanały są kontrolami
# Filtr Agilent: sygnał po normexp > 1,1 × 95. percentyl sond negatywnych (ControlType == -1)
# tej samej macierzy/kanału, w ≥ 1 próbce (limma User's Guide; jak w przetwarzaniu)
negctrl_cut <- function(m, ctype, q = 0.95, mult = 1.1)
  mult * apply(m[which(ctype == -1), , drop = FALSE], 2, quantile, probs = q, na.rm = TRUE)

dye_correct <- function(L, donor, dye, array) {          # jak w main_eksperymentalny_bez_duplikatow.R
  donor <- factor(donor); dyef <- as.numeric(dye)
  design <- cbind(model.matrix(~ 0 + donor), Cy5 = dyef)
  cb <- tryCatch(limma::duplicateCorrelation(L, design, block = array)$consensus.correlation, error = function(e) NA)
  fit <- if (is.finite(cb)) limma::lmFit(L, design, block = array, correlation = cb) else limma::lmFit(L, design)
  d <- fit$coefficients[, "Cy5"]
  L - outer(d, dyef) + 0.5 * d
}
# dye: list(donor = , dye = ) dla kanałów w kolejności Cy3 macierzy 1..n, Cy5 macierzy 1..n
pair_agilent <- function(files, single = FALSE, ctrl_ch = NULL, dye = NULL) {
  nm <- gsub("\\.txt\\.gz|\\.txt", "", basename(files))
  cols <- if (single) list(G = "gMedianSignal") else list(G = "gMedianSignal", R = "rMedianSignal")
  raw <- limma::read.maimages(files, source = "agilent", green.only = single, columns = cols, names = nm,
                       annotation = c("ControlType", "ProbeName"), verbose = FALSE)
  ct <- raw$genes$ControlType
  k  <- ct == 0                                            # sondy regularne (bez kontrolnych)
  bg <- limma::backgroundCorrect(raw, method = "normexp", verbose = FALSE)
  if (single) {
    pre <- log2p(raw$E[k, , drop = FALSE]); bgm <- bg$E[k, , drop = FALSE]
    post <- log2p(normalizeBetweenArrays(bgm, method = "quantile"))
    colnames(pre) <- colnames(post) <- nm
    cut <- negctrl_cut(bg$E, ct)
  } else {
    pre  <- cbind(log2p(raw$G[k, , drop = FALSE]), log2p(raw$R[k, , drop = FALSE]))
    post <- cbind(log2p(normalizeBetweenArrays(bg$G[k, , drop = FALSE], method = "quantile")),
                  log2p(normalizeBetweenArrays(bg$R[k, , drop = FALSE], method = "quantile")))
    colnames(pre) <- colnames(post) <- c(paste0(nm, "_Cy3"), paste0(nm, "_Cy5"))
    bgm <- cbind(bg$G[k, , drop = FALSE], bg$R[k, , drop = FALSE]); colnames(bgm) <- colnames(pre)
    if (!is.null(dye)) {                                    # GSE92453: kwantyle wszystkich kanałów razem + korekta barwnika
      post <- dye_correct(log2p(normalizeBetweenArrays(bgm, method = "quantile")),
                          dye$donor, dye$dye, rep(nm, 2))
      colnames(post) <- colnames(pre)
    }
    cut <- c(negctrl_cut(bg$G, ct), negctrl_cut(bg$R, ct))
    if (!is.null(ctrl_ch)) {                                # tylko kanały kontrolne
      keep_cols <- c(paste0(nm, "_Cy3")[grepl("G", ctrl_ch)], paste0(nm, "_Cy5")[grepl("R", ctrl_ch)])
      keep_idx <- match(keep_cols, colnames(pre))
      pre <- pre[, keep_cols, drop = FALSE]; post <- post[, keep_cols, drop = FALSE]
      bgm <- bgm[, keep_cols, drop = FALSE]; cut <- cut[keep_idx]
    }
  }
  names(cut) <- colnames(pre)
  above <- colSums(sweep(bgm, 2, cut, ">")); names(above) <- colnames(pre)
  list(pre = pre, post = post, type = "agilent", poziom = if (single) "probe, array" else "probe, channel",
       threshold = cut, threshold_pass = sum(rowSums(sweep(bgm, 2, cut, ">")) >= 1),
       n_total = nrow(pre), above_per_channel = above, n_neg = sum(ct == -1),
       note = if (!is.null(dye)) "AFTER = quantile on all channels together + gene-wise dye correction" else NULL)
}

pair_illumina_idat <- function(dir) {
  idat <- list.files(dir, "\\.idat$", full.names = TRUE, ignore.case = TRUE)
  bgx  <- list.files(dir, "\\.bgx$",  full.names = TRUE, ignore.case = TRUE)
  x <- limma::read.idat(idat, bgx[1])
  colnames(x$E) <- sub("^(GSM[0-9]+).*$", "\\1", basename(idat))
  x$other$Detection <- limma::detectionPValues(x)
  reg <- x$genes$Status == "regular"
  pre <- log2p(x$E[reg, , drop = FALSE])
  y <- limma::neqc(x, offset = 16)                         # tylko sondy regularne
  post <- y$E; colnames(post) <- colnames(pre)
  ids_pre <- if ("Probe_Id" %in% colnames(x$genes)) x$genes$Probe_Id[reg] else rownames(pre)
  ids_post <- if ("Probe_Id" %in% colnames(y$genes)) y$genes$Probe_Id else rownames(post)
  rownames(pre) <- ids_pre; rownames(post) <- ids_post
  g <- intersect(ids_pre, ids_post)
  det <- x$other$Detection[reg, , drop = FALSE]
  list(pre = pre[g, , drop = FALSE], post = post[g, , drop = FALSE], type = "illumina",
       poziom = "probe, array", n_detected = sum(rowSums(det < 0.05) >= 1), n_total = nrow(det),
       det_per_sample = setNames(colSums(det < 0.05), colnames(pre)))
}

pair_gse121372 <- function() {
  f <- list.files(raw_dir("A_way", "Illumina_humanRef-8_v2.0_expression_beadchip"),
                  "GSE121372_family\\.soft\\.gz$", full.names = TRUE)
  L <- readLines(gzfile(f[1]))
  tb <- grep("^!sample_table_begin", L); te <- grep("^!sample_table_end", L)
  titles <- trimws(sub("^!Sample_title\\s*=\\s*", "", L[grepl("^!Sample_title", L)]))
  vals <- list(); pv <- list()
  for (i in seq_along(tb)) {
    df <- read.table(text = paste(L[(tb[i] + 1):(te[i] - 1)], collapse = "\n"), header = TRUE, sep = "\t", stringsAsFactors = FALSE)
    vals[[titles[i]]] <- setNames(df[[2]], df[[1]]); pv[[titles[i]]] <- setNames(df[[3]], df[[1]])
  }
  # tylko kontrola 24 h: tę próbkę używa przetwarzanie (6 h to ta sama pula komórek, nie wchodzi do analizy)
  ctrl <- grep("control.*24", titles, ignore.case = TRUE, value = TRUE)
  if (length(ctrl) != 1) stop("GSE121372: nie znaleziono jednoznacznie próbki control 24 h")
  ids <- names(vals[[ctrl[1]]])
  post <- matrix(log2p(vals[[ctrl]][ids]), ncol = 1, dimnames = list(ids, ctrl))
  det <- matrix(pv[[ctrl]][ids], ncol = 1, dimnames = list(ids, ctrl))
  list(pre = NULL, post = post, type = "illumina", poziom = "probe, array (GeneSpring-processed data only)",
       n_detected = sum(rowSums(det < 0.05) >= 1), n_total = length(ids),
       det_per_sample = colSums(det < 0.05, na.rm = TRUE),
       note = "no raw data: GEO provides GeneSpring-processed values only; n = 1 (pool)")
}

pair_rnaseq <- function(counts, min_cpm = 1, min_prop = 0.5, extra = list()) {
  lib <- colSums(counts)
  cpm <- t(t(counts) / lib) * 1e6
  keep <- rowSums(cpm >= min_cpm) >= ceiling(min_prop * ncol(counts))   # jak w przetwarzaniu
  c(list(pre = log2(counts[keep, , drop = FALSE] + 1), post = log2(cpm[keep, , drop = FALSE] + 1),
         type = "rnaseq", poziom = "gene, library", lib_sizes = lib), extra)
}
read_fc <- function(f) {
  raw <- read.table(f, header = TRUE, sep = "\t", comment.char = "#", check.names = FALSE)
  cc <- grep("\\.bam$", colnames(raw), value = TRUE)
  m <- as.matrix(raw[, cc]); rownames(m) <- raw$Geneid; colnames(m) <- sub("\\.bam$", "", basename(cc))
  list(m = m, summary = tryCatch(read.delim(paste0(f, ".summary"), check.names = FALSE), error = function(e) NULL))
}
pair_rnaseq_endo <- function(dir, label) {
  fc <- read_fc(file.path(dir, "counts", paste0("counts_", label, ".txt")))
  runs <- read.delim(file.path(dir, "runs_control.tsv"), stringsAsFactors = FALSE)
  gsm <- runs$GSM[match(colnames(fc$m), runs$Run)]
  m <- t(rowsum(t(fc$m), group = gsm))                     # kilka runów jednej próbki → suma (jak w przetwarzaniu)
  pair_rnaseq(m, extra = list(fc_summary = fc$summary, bam_dir = file.path(dir, "bam"),
    run2gsm = setNames(runs$GSM, runs$Run),
    strandedness = tryCatch(readLines(file.path(dir, "counts", "strandedness.txt")), error = function(e) NA)))
}

load_pair <- function(arm) {
  test <- file.path("QC_output", "qc_pairs", paste0(arm, ".rds"))       # (do testów)
  if (file.exists(test)) return(readRDS(test))
  safe <- function(expr) tryCatch(expr, error = function(e) {
    cat("    !!! ", arm, ": nie udało się wczytać danych surowych: ", e$message, "\n", sep = ""); NULL })
  affy_dir <- function(ds) raw_dir("A_way", "Affymetrix_PrimeView_Human_Genome_U219_array_plate", ds, paste0("data_control_", ds))
  switch(arm,
    ARM1  = safe(pair_affy_cel(affy_dir("E-MTAB-7485"))),
    ARM6  = safe(pair_affy_cel(affy_dir("E-MTAB-7793"))),
    ARM12 = safe(pair_affy_emexp455()),
    ARM2  = safe(pair_agilent(list.files(raw_dir("B_way",
              "Agilent-072363_SurePrint_G3_Human_GE_v3_8x60K_Microarray_039494_[Probe_Name_Version]",
              "E-MTAB-6351", "data_control_E-MTAB-6351"), "NM.*\\.txt$", full.names = TRUE), single = TRUE)),
    # GSE92454: każda macierz = kontrola w jednym kanale + TEM w drugim → tylko kanał kontrolny
    ARM4  = safe({ f <- list.files(raw_dir("A_way",
              "Agilent-012391_Whole_Human_Genome_Oligo_Microarray_G4112A_(Probe_Name_version)",
              "Series_GSE92454", "data_control_vs_experiment_Series_GSE92454"), "\\.txt\\.gz$", full.names = TRUE)
              pair_agilent(f, ctrl_ch = ifelse(grepl("Control[AC]-Cy3", basename(f)), "G", "R")) }),
    # GSE92453: tylko 4 macierze kontrola-kontrola (C1-C4, GSM2429875-878), bez macierzy HLP
    ARM5  = safe(pair_agilent(list.files(raw_dir("A_way",
              "Agilent-014850_Whole_Human_Genome_Microarray_4x44K_G4112F_(Probe_Name_version)",
              "Series_GSE92453", "data_control_vs_experiment_Series_GSE92453"),
              "^GSM242987[5-8]_C.*\\.txt\\.gz$", full.names = TRUE), ctrl_ch = rep("GR", 4),
              dye = list(donor = c("C2", "C2", "C4", "C2", "C1", "C3", "C2", "C4"), dye = rep(0:1, each = 4)))),
    ARM3  = safe(pair_gse121372()),
    ARM10 = safe({ d <- file.path(base_endo, "GSE87295")
                   for (g in list.files(d, "\\.idat\\.gz$", full.names = TRUE)) {
                     out <- sub("\\.gz$", "", g); if (!file.exists(out)) writeBin(readBin(gzfile(g, "rb"), "raw", 1e8), out) }
                   pair_illumina_idat(d) }),
    ARM7  = safe({ fc <- read_fc(raw_dir("B_way", "Illumina_HiSeq_2500_(Homo_sapiens)", "counts", "counts_arm7.txt"))
                   pair_rnaseq(fc$m, extra = list(fc_summary = fc$summary,
                     bam_dir = raw_dir("B_way", "Illumina_HiSeq_2500_(Homo_sapiens)", "bam"))) }),
    ARM11 = safe(pair_rnaseq_endo(file.path(base_endo, "GSE116428"), "arm11")),
    ARM13 = safe(pair_rnaseq_endo(file.path(base_endo, "GSE219078"), "arm13")),
    NULL)
}

# ════════════════════════════════════════════════════════════════
# METRYKI SPÓJNOŚCI (liczone osobno przed i po normalizacji)
# ════════════════════════════════════════════════════════════════
subsample_rows <- function(m, n = 50000) if (nrow(m) > n) m[sample.int(nrow(m), n), , drop = FALSE] else m
clean <- function(m, rnaseq = FALSE) {
  m <- m[is.finite(rowSums(m)), , drop = FALSE]
  if (rnaseq) m <- m[rowMeans(m) > 1, , drop = FALSE]      # RNA-seq: bez genów niewyrażonych (same zera)
  m
}
rle_mat <- function(m) m - apply(m, 1, median)

qc_metrics <- function(m) {
  n <- ncol(m)
  med <- apply(m, 2, median); iqr <- apply(m, 2, IQR)
  out <- c(n = n, SD_median = NA, SD_IQR = NA, max_KS = NA, RLE_abs_median = NA,
           RLE_IQR_mean = NA, cor_mean = NA, cor_min = NA)
  if (n < 2) return(out)
  ks <- combn(n, 2, function(ij) {
    x <- m[sample.int(nrow(m), min(5000, nrow(m))), ij]
    suppressWarnings(unname(ks.test(x[, 1], x[, 2])$statistic)) })
  r <- rle_mat(m); cm <- cor(m, method = "spearman"); diag(cm) <- NA
  out[] <- c(n, sd(med), sd(iqr), max(ks), median(abs(apply(r, 2, median))),
             mean(apply(r, 2, IQR)), mean(cm, na.rm = TRUE), min(cm, na.rm = TRUE))
  out
}
# kierunek: TRUE = mniejsza wartość jest lepsza
better_lower <- c(SD_median = TRUE, SD_IQR = TRUE, max_KS = TRUE, RLE_abs_median = TRUE,
                  RLE_IQR_mean = TRUE, cor_mean = FALSE, cor_min = FALSE)

flag_outliers <- function(m) {
  n <- ncol(m); med <- apply(m, 2, median)
  cm <- cor(m, method = "spearman"); diag(cm) <- NA; mc <- colMeans(cm, na.rm = TRUE)
  r  <- rle_mat(m); rle_med <- apply(r, 2, median); rle_iqr <- apply(r, 2, IQR)
  if (n < 4) return(data.frame(sample = colnames(m), mean_cor_others = mc, RLE_median = rle_med,
                               RLE_IQR = rle_iqr, outlier = NA,
                               note = "n < 4: outliers assessed visually only"))
  # progi: 3 MAD od mediany zbioru, ale nie mniej niż minimalna różnica bezwzględna
  # (przy 4-5 próbkach MAD bywa bliskie zera i wtedy flagowane byłyby różnice bez znaczenia)
  out <- mc < median(mc) - max(3 * mad(mc), 0.02) | abs(rle_med) > 0.25 |
         rle_iqr > median(rle_iqr) + max(3 * mad(rle_iqr), 0.10)
  why <- trimws(paste(ifelse(mc < median(mc) - max(3 * mad(mc), 0.02), "low correlation;", ""),
                      ifelse(abs(rle_med) > 0.25, "shifted RLE;", ""),
                      ifelse(rle_iqr > median(rle_iqr) + max(3 * mad(rle_iqr), 0.10), "wide RLE;", "")))
  data.frame(sample = colnames(m), mean_cor_others = round(mc, 3), RLE_median = round(rle_med, 3),
             RLE_IQR = round(rle_iqr, 3), outlier = out,
             note = ifelse(out, paste("outlier candidate:", why), ""))
}

# ════════════════════════════════════════════════════════════════
# WYKRESY JEDNEGO ZBIORU: 4 wiersze (histogram, gęstość, boxplot, RLE) × 2 kolumny (przed | po)
# + osobna strona: mapy korelacji przed | po
# ════════════════════════════════════════════════════════════════
pal <- function(n) grDevices::hcl.colors(max(n, 2), "Dark 3")[seq_len(n)]   # kolory na próbkę (wykresy gęstości)
short <- function(x) { x <- sub("^KRA_U219_|^GSM|_Cy[35]$", "", x); substr(x, 1, 22) }

p_hist <- function(m, main, col, thr = NULL) {
  v <- as.vector(m); hist(v, breaks = 100, col = col, border = NA, main = main, cex.main = 0.85,
                          xlab = "log2 expression", ylab = "count")
  if (!is.null(thr)) abline(v = log2(thr), lty = 2, col = "grey20")
}
COL_BEFORE <- "#BDBDBD"; COL_AFTER <- "#525252"          # odcienie szarości: przed = jasny, po = ciemny
FILL_BEFORE <- "#E6E6E6"; FILL_AFTER <- "#A6A6A6"
p_hist_overlay <- function(pre, post, main) {
  vals <- list(before = if (!is.null(pre)) as.vector(pre), after = as.vector(post))
  vals <- vals[!vapply(vals, is.null, logical(1))]
  br <- seq(floor(min(unlist(vals))), ceiling(max(unlist(vals))), length.out = 121)
  h <- lapply(vals, hist, breaks = br, plot = FALSE)
  plot(NULL, xlim = range(br), ylim = c(0, max(sapply(h, function(z) max(z$density))) * 1.05),
       main = main, cex.main = 0.85, xlab = "log2 expression", ylab = "density")
  if (!is.null(h$before)) plot(h$before, freq = FALSE, add = TRUE, col = adjustcolor(COL_BEFORE, 0.7), border = NA)
  plot(h$after, freq = FALSE, add = TRUE, col = adjustcolor(COL_AFTER, 0.55), border = NA)
  legend("topright", c(if (!is.null(h$before)) "before normalization", "after normalization"),
         fill = c(if (!is.null(h$before)) adjustcolor(COL_BEFORE, 0.7), adjustcolor(COL_AFTER, 0.55)),
         border = NA, bty = "n", cex = 0.75)
}
p_dens <- function(m, main) {
  ds <- lapply(seq_len(ncol(m)), function(j) density(m[, j]))
  plot(NULL, xlim = range(sapply(ds, function(d) range(d$x))),
       ylim = c(0, 1.05 * max(sapply(ds, function(d) max(d$y)))),
       main = main, cex.main = 0.85, xlab = "log2 expression", ylab = "density")
  cl <- pal(ncol(m)); hl <- colnames(m) %in% c(HL, HL_EXCL)
  for (j in which(!hl)) lines(ds[[j]], col = cl[j], lwd = 1.3)
  for (j in which(hl))  lines(ds[[j]], col = "black", lwd = 2.6, lty = 2)      # oznaczone: czarna przerywana
  if (ncol(m) <= 16) legend("topright", mark(colnames(m)), col = ifelse(hl, "black", cl),
                            lwd = ifelse(hl, 2.6, 1.3), lty = ifelse(hl, 2, 1), cex = 0.5, bty = "n")
}
mark <- function(x) paste0(short(x), ifelse(x %in% HL_EXCL, " [EXCL.]", ifelse(x %in% HL, " [!]", "")))
p_box <- function(m, main, col) {
  hl <- colnames(m) %in% c(HL, HL_EXCL)
  boxplot(m, outline = FALSE, las = 2, names = mark(colnames(m)), cex.axis = 0.55,
          col = ifelse(hl, "grey15", col), border = ifelse(hl, "black", "grey30"),
          main = main, cex.main = 0.85, ylab = "log2 expression")
}
p_rle <- function(m, main, col) {
  if (ncol(m) < 2) { plot.new(); title(paste0(main, ": n = 1, RLE not applicable"), cex.main = 0.85); return(invisible()) }
  r <- rle_mat(m); st <- boxplot(r, plot = FALSE)$stats
  hl <- colnames(m) %in% c(HL, HL_EXCL)
  boxplot(r, outline = FALSE, las = 2, names = mark(colnames(m)), cex.axis = 0.55,
          col = ifelse(hl, "grey15", col), border = ifelse(hl, "black", "grey30"),
          main = main, cex.main = 0.85, ylab = "RLE (log2 - gene median)",
          ylim = range(c(-1, 1, st)))
  abline(h = 0, col = "grey30", lty = 2)
}
p_cor <- function(m, main, zlim) {
  cm <- cor(m, method = "spearman"); n <- ncol(cm)
  image(1:n, 1:n, cm[, n:1], col = grDevices::grey.colors(50, start = 0.95, end = 0.25),
        zlim = zlim, axes = FALSE, xlab = "", ylab = "", main = main, cex.main = 0.85)
  axis(1, 1:n, short(colnames(cm)), las = 2, cex.axis = 0.55)
  axis(2, 1:n, rev(short(colnames(cm))), las = 2, cex.axis = 0.55)
  if (n <= 12) text(rep(1:n, n), rep(n:1, each = n), sprintf("%.2f", cm), cex = 0.6,
                    col = ifelse(cm > mean(zlim), "white", "black"))
}

# ════════════════════════════════════════════════════════════════
# PĘTLA PO ZBIORACH
# ════════════════════════════════════════════════════════════════
metr_rows <- list(); out_rows <- list(); ds_rows <- list(); objs <- list()
qc_pdf(file.path(OUT, "1-4_QC_per_dataset_before_after_normalization.pdf"), 11, if (DODATKI) 18 else 15)
for (i in seq_len(nrow(manifest))) {
  mf <- manifest[i, ]; arm <- mf$arm
  lab <- paste0(mf$dataset, " (", mf$cell_type, ", ", mf$platform, "): ", role_en(mf$rola))
  cat("\n=== QC ", arm, ": ", lab, "\n", sep = "")
  qc <- load_pair(arm)
  if (is.null(qc) || is.null(qc$post)) { cat("    -> pominięty (brak danych surowych)\n"); next }
  idx  <- if (nrow(qc$post) > 50000) sample.int(nrow(qc$post), 50000) else seq_len(nrow(qc$post))
  fin_pre <- if (is.null(qc$pre)) TRUE else is.finite(rowSums(qc$pre[idx, , drop = FALSE]))
  ok   <- idx[is.finite(rowSums(qc$post[idx, , drop = FALSE])) & fin_pre]   # te same wiersze przed i po
  post <- qc$post[ok, , drop = FALSE]
  pre  <- if (!is.null(qc$pre)) qc$pre[ok, , drop = FALSE] else NULL
  objs[[arm]] <- list(post = read_processed(mf$path), mf = mf)       # macierz genowa ; do PCA

  # metryki przed → po
  mpost <- qc_metrics(post); mpre <- if (!is.null(pre)) qc_metrics(pre) else NA * mpost
  for (k in names(better_lower)) {
    a <- mpre[[k]]; b <- mpost[[k]]
    verdict <- if (is.na(a) || is.na(b)) "n/d" else if (abs(a - b) < 1e-9) "bez zmian"
               else if ((b < a) == better_lower[[k]]) "poprawa" else "pogorszenie"
    metr_rows[[length(metr_rows) + 1]] <- data.frame(
      arm = arm, dataset = mf$dataset, rola = mf$rola, metryka = k,
      przed = round(a, 4), po = round(b, 4), ocena = verdict,
      n_przed = mpre[["n"]], n_po = mpost[["n"]], stringsAsFactors = FALSE)
  }
  fo <- flag_outliers(post); fo$arm <- arm; fo$dataset <- mf$dataset
  excl <- WYKLUCZONE[[arm]]
  fo$excluded <- fo$sample %in% names(excl)
  fo$exclusion_reason <- ifelse(fo$excluded, unname(excl[fo$sample]), "")
  out_rows[[arm]] <- fo
  HL <- fo$sample[fo$outlier %in% TRUE]; HL_EXCL <- names(excl)
  objs[[arm]]$post_qc <- post; objs[[arm]]$HL <- HL; objs[[arm]]$HL_EXCL <- HL_EXCL

  ds_rows[[arm]] <- data.frame(
    arm = arm, dataset = mf$dataset, cell_type = mf$cell_type, platform = mf$platform, role = role_en(mf$rola),
    file_after = mf$path, n_before = if (is.null(pre)) NA else ncol(pre), n_after = ncol(post),
    comparison_level = if (!is.null(qc$poziom)) qc$poziom else "", features = nrow(qc$post),
    genes_in_final_file = nrow(objs[[arm]]$post),
    detection_filter_Illumina = if (!is.null(qc$n_detected)) paste0(qc$n_detected, "/", qc$n_total, " probes with detection p < 0.05 in ≥ 1 sample") else "",
    signal_threshold_Agilent = if (!is.null(qc$threshold_pass)) paste0(qc$threshold_pass, "/", qc$n_total,
                     " probes > 1.1 × P95 of negative controls (", qc$n_neg, ") in ≥ 1 channel") else "",
    RNA_degradation_slope = if (!is.null(qc$rna_deg_slope)) paste(round(qc$rna_deg_slope, 2), collapse = "; ") else "",
    strandedness = if (!is.null(qc$strandedness)) paste(qc$strandedness, collapse = " ") else "",
    outlier_candidates = sum(fo$outlier, na.rm = TRUE), notes = if (!is.null(qc$note)) qc$note else "",
    stringsAsFactors = FALSE)
  objs[[arm]]$qc <- qc[setdiff(names(qc), c("pre", "post"))]

  # jedna strona na zbiór: histogram, gęstość, boxplot, RLE, korelacja (wiersze) × przed | po (kolumny)
  # wiersz 1: jeden histogram z nałożonym „przed” i „po”; dalej przed | po
  if (DODATKI) layout(matrix(c(1, 1, 2:9), 5, 2, byrow = TRUE), heights = c(1, 1, 1.15, 1.15, 1.5))
  else         layout(matrix(c(1, 1, 2:7), 4, 2, byrow = TRUE), heights = c(1, 1, 1.15, 1.15))
  par(mar = c(7, 6, 3.2, 1), oma = c(0, 0, 6, 0))
  thr <- NULL   # próg Agilent dotyczy danych po normexp, nie surowych ; pokazany w pliku 6
  p_hist_overlay(pre, post, "Histogram of all values, before vs after normalization")
  rows <- list(
    function(m, s) p_dens(m, paste0("Density (", tolower(s), " normalization)")),
    function(m, s) p_box(m, paste0("Boxplots (", tolower(s), " normalization)"), if (s == "BEFORE") FILL_BEFORE else FILL_AFTER),
    function(m, s) p_rle(m, paste0("RLE (", tolower(s), " normalization)"), if (s == "BEFORE") FILL_BEFORE else FILL_AFTER))
  for (f in rows) {
    if (!is.null(pre)) f(pre, "BEFORE") else { plot.new(); title("no data before normalization", cex.main = 0.85) }
    f(post, "AFTER")
  }
  if (DODATKI) {
  cvals <- c(if (!is.null(pre) && ncol(pre) > 1) cor(pre, method = "spearman"),
             if (ncol(post) > 1) cor(post, method = "spearman"))
  zl <- c(min(c(cvals, 0.9), na.rm = TRUE), 1)                 # wspólna skala przed/po
  if (!is.null(pre) && ncol(pre) > 1) p_cor(pre, "Spearman correlation (before normalization)", zl) else { plot.new(); title("Correlation (before normalization): n/a", cex.main = 0.85) }
  if (ncol(post) > 1) p_cor(post, "Spearman correlation (after normalization)", zl) else { plot.new(); title("Correlation (after normalization): n = 1", cex.main = 0.85) }
  }
  mtext(paste0(arm, "  ", lab, "\ncompared at level: ", qc$poziom,
               if (!is.null(qc$note)) paste0("; ", qc$note) else "",
               if (length(HL) || length(HL_EXCL)) "\ndark: [!] outlier candidate, [EXCL.] excluded after QC" else ""),
        outer = TRUE, cex = 0.9, font = 2, line = 1)
}
dev.off()

# ════════════════════════════════════════════════════════════════
# 8. DODATKOWE WYKRESY DO OCENY WZROKOWEJ (poza formularzem)
#    dla każdego zbioru (po normalizacji): mapa korelacji Spearmana + PCA w obrębie zbioru;
#    dla RNA-seq dodatkowo: skład biblioteki (featureCounts) i odsetek zmapowanych (HISAT2)
# ════════════════════════════════════════════════════════════════
hisat_rate <- function(bam_dir, runs) {
  vapply(runs, function(r) {
    f <- file.path(bam_dir, paste0(r, "_hisat2.log"))
    if (!file.exists(f)) return(NA_real_)
    l <- grep("overall alignment rate", readLines(f, warn = FALSE), value = TRUE)
    if (!length(l)) NA_real_ else as.numeric(sub("%.*$", "", tail(l, 1)))
  }, numeric(1))
}
p_libs <- function(q, main, hl_runs) {
  fs <- q$fc_summary; if (is.null(fs)) { plot.new(); title("no featureCounts .summary", cex.main = 0.85); return(invisible()) }
  m <- as.matrix(fs[, -1, drop = FALSE]); rownames(m) <- fs[[1]]
  colnames(m) <- sub("\\.bam$", "", basename(colnames(m)))
  m <- m[rowSums(m) > 0, , drop = FALSE]
  grp <- ifelse(rownames(m) %in% c("Assigned", "Unassigned_NoFeatures", "Unassigned_MultiMapping",
                                   "Unassigned_Ambiguity", "Unassigned_Unmapped"), rownames(m), "inne")
  m <- rowsum(m, grp)[intersect(c("Assigned", "Unassigned_Ambiguity", "Unassigned_MultiMapping",
                                  "Unassigned_NoFeatures", "Unassigned_Unmapped", "inne"), unique(grp)), , drop = FALSE]
  pct <- 100 * sweep(m, 2, colSums(m), "/")
  cols <- c(Assigned = "grey20", Unassigned_Ambiguity = "grey45", Unassigned_MultiMapping = "grey60",
            Unassigned_NoFeatures = "grey78", Unassigned_Unmapped = "grey90", inne = "white")[rownames(pct)]
  rate <- if (!is.null(q$bam_dir)) hisat_rate(q$bam_dir, colnames(pct)) else rep(NA, ncol(pct))
  nm <- colnames(pct); if (!is.null(q$run2gsm)) nm <- paste0(nm, " (", q$run2gsm[nm], ")")
  nm <- paste0(nm, ifelse(colnames(pct) %in% hl_runs, "  ◄", ""))
  par(mar = c(9, 5, 4, 11), xpd = NA)
  b <- barplot(pct, col = cols, border = "white", las = 2, names.arg = nm, cex.names = 0.55,
               ylab = "% of reads (featureCounts)", main = main, cex.main = 0.85, ylim = c(0, 115))
  text(b, 103, paste0(round(colSums(m) / 1e6, 1), "M"), cex = 0.5)
  text(b, 110, ifelse(is.na(rate), "", paste0(rate, "%")), cex = 0.5)
  text(par("usr")[1], c(103, 110), c("reads", "aligned"), pos = 2, cex = 0.5)
  legend(par("usr")[2], 100, rev(rownames(pct)), fill = rev(cols), cex = 0.6, bty = "n")
  par(xpd = FALSE)
}
p_pca_within <- function(m, main, hl, hl_excl) {
  if (ncol(m) < 3) { plot.new(); title(paste(main, ": n < 3"), cex.main = 0.85); return(invisible()) }
  top <- head(order(apply(m, 1, var), decreasing = TRUE), 2000)
  p <- prcomp(t(m[top, ])); ve <- round(100 * p$sdev[1:2]^2 / sum(p$sdev^2), 1)
  is_h <- colnames(m) %in% c(hl, hl_excl)
  plot(p$x[, 1:2], pch = ifelse(colnames(m) %in% hl_excl, 4, ifelse(is_h, 17, 16)),
       col = ifelse(is_h, "black", "grey55"), cex = 1.4,
       xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"), main = main, cex.main = 0.85)
  text(p$x[, 1:2], mark(colnames(m)), pos = 3, cex = 0.5)
}
qc_pdf(file.path(OUT, "8_additional_visual_assessment.pdf"), 14, 6)
for (arm in names(objs)) {
  o <- objs[[arm]]; if (is.null(o$post_qc)) next
  HL <- o$HL; HL_EXCL <- o$HL_EXCL
  rn <- identical(o$qc$type, "rnaseq")
  layout(matrix(1:(if (rn) 3 else 2), 1)); par(mar = c(9, 9, 4, 1), oma = c(0, 0, 2.5, 0))
  m <- o$post_qc
  if (ncol(m) > 1) { cm <- cor(m, method = "spearman"); p_cor(m, "Spearman correlation (after normalization)", c(min(c(cm, 0.9)), 1)) }
  else { plot.new(); title("n = 1", cex.main = 0.85) }
  par(mar = c(5, 5, 4, 1)); p_pca_within(m, "Within-dataset PCA (after normalization)", HL, HL_EXCL)
  if (rn) {
    runs_hl <- if (!is.null(o$qc$run2gsm)) names(o$qc$run2gsm)[o$qc$run2gsm %in% c(HL, HL_EXCL)] else c(HL, HL_EXCL)
    p_libs(o$qc, "Library composition and alignment (◄ = flagged)", runs_hl)
  }
  mtext(paste0(arm, "  ", o$mf$dataset, " (", o$mf$cell_type, "): ", role_en(o$mf$rola),
               "   |   dark: [!] outlier candidate, X/[EXCL.] excluded after QC"),
        outer = TRUE, cex = 0.85, font = 2, line = 0.5)
}
dev.off()

metr <- do.call(rbind, metr_rows)
if (DODATKI) write.csv(metr, file.path(OUT, "table_metrics_before_after.csv"), row.names = FALSE)
write.csv(do.call(rbind, out_rows), file.path(OUT, "table_outlier_samples.csv"), row.names = FALSE)
write.csv(do.call(rbind, ds_rows), file.path(OUT, "table_QC_datasets.csv"), row.names = FALSE)

# czytelne podsumowanie: czy normalizacja poprawiła zgodność rozkładów i spójność ekspresji
if (DODATKI) {
  cat("\n=== Normalizacja: przed → po (poprawa / pogorszenie / bez zmian / n/d) ===\n")
  print(table(metr$dataset, metr$ocena))
}

# ════════════════════════════════════════════════════════════════
# 5. FILTR DETEKCJI (Illumina) i 6. PRÓG SYGNAŁU (Agilent)
# ════════════════════════════════════════════════════════════════
bar_draw <- function(tab, col_pct, labels, main, ylab, thr_line = NULL) {
  # słupki poziome: podpisy próbek czytelne bez obracania głowy
  v <- rev(tab[[col_pct]]); lab <- rev(labels)                     # pierwsza próbka na górze
  par(oma = c(0, 0, 2, 0), mar = c(5, max(8, 0.42 * max(nchar(lab))), 1, 2))
  b <- barplot(v, names.arg = lab, horiz = TRUE, las = 1, cex.names = 0.7, col = COL_AFTER, space = 0.5,
               border = NA, xlim = c(0, 108), xaxt = "n", xlab = ylab)
  mtext(main, side = 3, outer = TRUE, line = 0.5, font = 2, cex = 0.95)   # tytuł na środku całej ryciny
  axis(1, at = seq(0, 100, 20))
  text(v, b, labels = sprintf("%.1f%%", v), pos = 4, cex = 0.75, offset = 0.3)   # procent przy końcu słupka
  if (!is.null(thr_line)) abline(v = thr_line, lty = 2)
}
bar_lab <- function(x) { x <- sub("^GSM", "", x); sub("_(Cy[35])$", " (\\1 channel)", x) }   # pełne nazwy, kanał w nawiasie
bar_pdf <- function(tab, col_pct, labels, file, main, ylab, thr_line = NULL) {
  w <- 7.5; h <- max(3, 0.24 * nrow(tab) + 1.6)
  qc_pdf(file, w, h); bar_draw(tab, col_pct, labels, main, ylab, thr_line); dev.off()
  grDevices::svg(sub("\\.pdf$", ".svg", file), width = w, height = h)          # ta sama ryc. jako SVG (do prezentacji)
  bar_draw(tab, col_pct, labels, main, ylab, thr_line); dev.off()
}
det_tab <- do.call(rbind, lapply(names(objs), function(a) {
  q <- objs[[a]]$qc; if (is.null(q$det_per_sample)) return(NULL)
  data.frame(arm = a, dataset = objs[[a]]$mf$dataset, sample = names(q$det_per_sample),
             probes_p_lt_0.05 = as.integer(q$det_per_sample), probes_total = q$n_total,
             percent = round(100 * q$det_per_sample / q$n_total, 1),
             kept_after_filter = q$n_detected,
             percent_kept = round(100 * q$n_detected / q$n_total, 1))
}))
if (!is.null(det_tab)) {
  write.csv(det_tab, file.path(OUT, "5_detection_filter_Illumina.csv"), row.names = FALSE)
  bar_pdf(det_tab, "percent", paste0(det_tab$dataset, ": ", bar_lab(det_tab$sample)),
          file.path(OUT, "5_detection_filter_Illumina.pdf"),
          "Illumina: % of probes detected (detection p < 0.05)", "% of probes")
}
agi_tab <- do.call(rbind, lapply(names(objs), function(a) {
  q <- objs[[a]]$qc; if (is.null(q$above_per_channel)) return(NULL)
  data.frame(arm = a, dataset = objs[[a]]$mf$dataset, channel = names(q$above_per_channel),
             threshold_linear = round(q$threshold, 1), threshold_log2 = round(log2(q$threshold), 2),
             probes_above_threshold = as.integer(q$above_per_channel), probes_total = q$n_total,
             percent = round(100 * q$above_per_channel / q$n_total, 1),
             kept_after_filter = q$threshold_pass,
             percent_kept = round(100 * q$threshold_pass / q$n_total, 1))
}))
if (!is.null(agi_tab)) {
  write.csv(agi_tab, file.path(OUT, "6_signal_threshold_Agilent.csv"), row.names = FALSE)
  bar_pdf(agi_tab, "percent", paste0(agi_tab$dataset, ": ", bar_lab(agi_tab$channel)),
          file.path(OUT, "6_signal_threshold_Agilent.pdf"),
          "Agilent: % of probes > 1.1 × 95th percentile of negative controls (after normexp)", "% of probes")
}

# ════════════════════════════════════════════════════════════════
# 7. PCA PRZED KOREKTĄ EFEKTU PARTII I PO NIEJ
# Geny wspólne; A: log2; B: z-score w obrębie próbki (usuwa różnice skali platform);
# C: B + ComBat (batch = zbiór). Warunek eksperymentalny = typ komórek. Ponieważ każdy zbiór
# zawiera jeden typ komórek (zbiór splątany z warunkiem), modelu ~ typ nie da się dopasować:
# ComBat liczony osobno w obrębie typu komórek (≥ 2 zbiory), więc różnice między typami zostają.
# Korekta wyłącznie do wizualizacji.
# Miara: średnia szerokość sylwetki (PC1-PC5) dla podziału wg zbioru (efekt partii; po ComBat
# powinna spaść) i wg typu komórek (sygnał biologiczny; powinien zostać).
# ════════════════════════════════════════════════════════════════
# rozsuwa nachodzące na siebie podpisy w pionie (prosty „repel”)
spread_labels <- function(x, y, dx, dy, iter = 50) {
  for (k in seq_len(iter)) {
    moved <- FALSE
    for (i in seq_along(x)) for (j in seq_along(x)) if (i < j &&
        abs(x[i] - x[j]) < dx && abs(y[i] - y[j]) < dy) {
      s <- if (y[i] >= y[j]) 1 else -1
      y[i] <- y[i] + s * dy / 2; y[j] <- y[j] - s * dy / 2; moved <- TRUE
    }
    if (!moved) break
  }
  y
}
pca_set <- function(roles, tag, title) {
  arms <- manifest$arm[manifest$rola %in% roles]
  mats <- lapply(arms, function(a) objs[[a]]$post); names(mats) <- arms
  common <- Reduce(intersect, lapply(mats, rownames))
  X <- do.call(cbind, lapply(arms, function(a) { m <- mats[[a]][common, , drop = FALSE]
                                                colnames(m) <- paste0(a, ":", colnames(m)); m }))
  samp <- manifest[match(sub(":.*$", "", colnames(X)), manifest$arm), c("arm", "dataset", "cell_type", "rola", "platform")]
  samp$technika <- ifelse(grepl("^RNAseq", samp$platform), "RNA-seq", "microarray")
  Z <- scale(X)                                   # z-score w obrębie próbki (jak w analizie głównej)
  combat <- function(M) {
    if (!requireNamespace("sva", quietly = TRUE)) { cat("    !!! brak pakietu sva\n"); return(NULL) }
    out <- M
    for (ct in unique(samp$cell_type)) {          # ComBat osobno w obrębie typu komórek (batch = zbiór)
      idx <- which(samp$cell_type == ct); b <- factor(samp$dataset[idx])
      if (nlevels(b) < 2) next
      Mi <- M[, idx, drop = FALSE]; keep <- apply(Mi, 1, var) > 0
      out[keep, idx] <- sva::ComBat(Mi[keep, , drop = FALSE], batch = b, mod = NULL,
                                    mean.only = any(table(b) < 2))
    }
    out
  }
  run <- function(M) {
    M <- M[apply(M, 1, var) > 0, , drop = FALSE]
    top <- head(order(apply(M, 1, var), decreasing = TRUE), 2000)
    p <- prcomp(t(M[top, , drop = FALSE]))
    k <- min(5, ncol(p$x)); d <- dist(p$x[, 1:k, drop = FALSE])
    sil <- function(g) if (requireNamespace("cluster", quietly = TRUE) && length(unique(g)) > 1)
      round(mean(cluster::silhouette(as.integer(factor(g)), d)[, 3]), 2) else NA
    list(x = p$x[, 1:2], ve = round(100 * p$sdev[1:2]^2 / sum(p$sdev^2), 1),
         sil_tech = sil(samp$technika), sil_ct = sil(samp$cell_type), sil_ds = sil(samp$dataset))
  }
  pcs <- list("A: before correction (log2)" = run(X),
              "B: within-sample z-score (main-analysis input)" = run(Z))
  Zc <- combat(Z); if (!is.null(Zc)) pcs[["C: z-score + ComBat within cell type"]] <- run(Zc)

  ct_col <- c(HPMC = "#D55E00", HUVEC = "#0072B2", HDMEC = "#009E73", BEC = "#CC79A7")   # Okabe-Ito (bezpieczne dla daltonistów)
  te_pch <- c("microarray" = 16, "RNA-seq" = 17)
  draw <- function() {
    par(mfrow = c(1, length(pcs)), mar = c(5, 5, 6, 1), oma = c(3.5, 0, 2.5, 0))
    for (nm in names(pcs)) {
      p <- pcs[[nm]]
      rx <- range(p$x[, 1]); ry <- range(p$x[, 2])
      plot(p$x, col = ct_col[samp$cell_type], pch = te_pch[samp$technika], cex = 1.5,
           xlim = rx + c(-0.08, 0.08) * diff(rx), ylim = ry + c(-0.08, 0.15) * diff(ry),
           xlab = paste0("PC1 (", p$ve[1], "%)"), ylab = paste0("PC2 (", p$ve[2], "%)"),
           main = paste0(nm, "\nsilhouette; technology: ", p$sil_tech, " | cell type: ", p$sil_ct,
                         " | dataset: ", p$sil_ds), cex.main = 0.85)
      # podpis zbioru nad jego punktami (nie na nich)
      cen <- aggregate(as.data.frame(p$x), list(ds = samp$dataset), function(v) c(mean = mean(v), max = max(v)))
      cen <- data.frame(ds = cen$ds, x = cen$PC1[, "mean"], y = cen$PC2[, "max"])
      if (startsWith(nm, "C:")) {
        # po ComBat zbiory jednego typu komórek nakładają się (o to chodzi), więc podpisujemy tylko
        # zbiory, które są jedynym zbiorem swojego typu komórek (np. E-MEXP-455, BEC)
        ct_of <- samp$cell_type[match(cen$ds, samp$dataset)]
        cen <- cen[ct_of %in% names(which(tapply(samp$dataset, samp$cell_type, function(d) length(unique(d))) == 1)), ]
      }
      if (nrow(cen)) {
        cen$y <- spread_labels(cen$x, cen$y + 0.05 * diff(ry), 0.12 * diff(rx), 0.045 * diff(ry))
        text(cen$x, cen$y, cen$ds, cex = 0.8, col = "grey15")
      }
    }
    par(fig = c(0, 1, 0, 1), oma = c(0, 0, 0, 0), mar = c(0, 0, 0, 0), new = TRUE); plot.new()
    ctp <- names(ct_col)[names(ct_col) %in% samp$cell_type]
    mtext(title, side = 3, line = -1.5, font = 2, cex = 1.1)
    legend("bottom", c(ctp, names(te_pch)), col = c(ct_col[ctp], "grey30", "grey30"),
           pch = c(rep(15, length(ctp)), te_pch), horiz = TRUE, bty = "n", cex = 0.9, pt.cex = 1.6,
           title = "colour: cell type   |   shape: measurement technology")
  }
  f <- file.path(OUT, paste0("7_PCA_before_after_ComBat_", tag))
  qc_pdf(paste0(f, ".pdf"), 7.2 * length(pcs), 8); draw(); dev.off()
  grDevices::svg(paste0(f, ".svg"), width = 7.2 * length(pcs), height = 8); draw(); dev.off()   # do prezentacji
  sil_tab <- data.frame(set = tag, variant = names(pcs),
                        silhouette_technology = sapply(pcs, `[[`, "sil_tech"),
                        silhouette_cell_type = sapply(pcs, `[[`, "sil_ct"),
                        silhouette_dataset = sapply(pcs, `[[`, "sil_ds"), common_genes = length(common))
  cat("\n=== PCA ", tag, " (geny wspólne: ", length(common), ") ===\n", sep = ""); print(sil_tab, row.names = FALSE)
  sil_tab
}
sil <- rbind(pca_set(c("glowna", "walidacja_exvivo"), "main_analysis",
                     "Main-analysis datasets + ex vivo validation (E-MEXP-455)"),
             pca_set(c("glowna", "walidacja_exvivo", "wrazliwosc"), "with_sensitivity_analyses",
                     "Main analysis + ex vivo validation + sensitivity datasets (GSE92454, E-MTAB-7793)"))
write.csv(sil, file.path(OUT, "7_PCA_silhouette.csv"), row.names = FALSE)
cat("\n--- QC FINISHED: ", OUT, "/ ---\n", sep = "")
