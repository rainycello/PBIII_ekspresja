rm(list = ls())
## =============================================================================
## tozsamosc_wspolna.R
##
## Wspólna kontrola tożsamości komórek: WSZYSTKIE próbki kontrolne ze WSZYSTKICH zbiorów naraz
## (analiza główna, wrażliwość, ex vivo E-MEXP-455 i Kawka 2024), identyczną metodą dla każdej próbki.
##
## Kroki dla każdej próbki:
##   1. znormalizowane wartości log2 (jak w analizie głównej);
##   2. z-score w obrębie próbki: z = (log2 genu - średnia) / SD, gdzie średnia i SD są liczone
##      z genów "linijki", czyli genów zmierzonych we WSZYSTKICH 12 zbiorach, łącznie z Kawką
##      (ta sama linijka dla każdej próbki);
##   3. wynik mezotelialny = średnia z genów panelu mezotelium; wynik śródbłonkowy = średnia z
##      genów panelu śródbłonka (geny panelu zmierzone we wszystkich 12 zbiorach);
##   4. margines tożsamości = wynik własnego typu minus wynik drugiego typu
##      (HPMC: mezotelialny - śródbłonkowy; EC: śródbłonkowy - mezotelialny);
##   5. IDENTITY FAILED, gdy margines <= 0 (markery drugiego typu co najmniej tak wysokie jak własne).
##      LOW MARKERS (wynik własnego typu > 1 SD poniżej mediany wszystkich próbek tego typu) to tylko
##      ostrzeżenie, nie podstawa wykluczenia.
##
## Warianty wrażliwości (raport, nic nie wykluczamy):
##   - linijka 9404: średnia i SD z genów wspólnych dla 11 zbiorów publicznych (bez Kawki; dla Kawki
##     ich część obecna w jej macierzy), czyli poprzednia wersja główna;
##   - panel bez KDR (HPA: KDR jest "group enriched" także w komórkach mezotelium);
##   - panel bez BNC1 (słabe poparcie w literaturze);
##   - panel bez KDR i bez BNC1.
##
## Niczego nie nadpisuje poza własnym folderem wyników. Wyniki: walidacja_tozsamosci_wspolna/
## Uruchom z katalogu projektu:
##   ~/miniconda/bin/Rscript tozsamosc_wspolna.R 2>&1 | tee tozsamosc_wspolna.log
## =============================================================================
suppressMessages({ library(openxlsx); library(ggplot2); library(ggrepel) })

OUT <- Sys.getenv("WYNIKI_TOZS", "walidacja_tozsamosci_wspolna")   # inny folder wyników przez zmienną środowiskową
if (dir.exists(OUT)) stop("Folder wyników już istnieje, nie nadpisuję: ", OUT, "\nZarchiwizuj go (mv) i uruchom ponownie.", call. = FALSE)
## GSE116428: tabela tożsamości obejmuje WSZYSTKIE kontrole, także bibliotekę wykluczoną w QC,
## dlatego wczytujemy macierz z 16 kontrolami (gse116428_z_wykluczona.R). Analiza główna dalej używa 15.
PLIK_GSE116428 <- Sys.getenv("PLIK_GSE116428", "v2_adnotacja_z_GSM3231495/processed_data/exp_rnaseq_ARM11_GSE116428.csv")
## próbki wykluczone w QC (przed sprawdzeniem tożsamości): pokazujemy je w tabeli, ale nie
## wchodzą do median odniesienia typu komórek
QC_WYKLUCZONE <- c(GSM3231495 = "excluded in QC: 20.3% of reads assigned to genes (other libraries 36.5% to 55.5%); outlier in RLE and correlation")
DIR_NOFILTER <- "v2_nofilter"
## Bulk RNA-seq według reguły z adnotacji (rnaseq_z_zerami.R): geny z zerem zliczeń w całym zbiorze
## mają wartość 0 zamiast wypadać. Dla zbiorów RNA-seq plik MUSI pochodzić z DIR_ADNOTACJA.
DIR_ADNOTACJA <- Sys.getenv("DIR_ADNOTACJA", "v2_adnotacja")
RNASEQ_PLIKI <- c("processed_data_eksp/exp_rnaseq_ARM7.csv", "processed_data/exp_rnaseq_ARM11_GSE116428.csv",
                  "processed_data/exp_rnaseq_ARM13_GSE219078.csv")
wybierz_plik <- function(f) {
  if (grepl("\\.xlsx$", f)) return(f)
  if (f %in% RNASEQ_PLIKI) {
    a <- file.path(DIR_ADNOTACJA, f)
    if (!file.exists(a)) stop("Brak pliku RNA-seq z regułą z adnotacji: ", a, "\nNajpierw uruchom: ~/miniconda/bin/Rscript rnaseq_z_zerami.R", call. = FALSE)
    return(a)
  }
  file.path(DIR_NOFILTER, f)
}
PROG_NIEDOBOR <- 1
GSE121372_KOLUMNA <- "24"
PANEL <- list(meso = c("CALB2", "BNC1", "KRT8", "KRT19"), endo = c("KDR", "SOX18", "RAMP2", "CLDN5"))
WARIANTY_PANELU <- list(
  main          = PANEL,
  without_KDR   = list(meso = PANEL$meso, endo = setdiff(PANEL$endo, "KDR")),
  without_BNC1  = list(meso = setdiff(PANEL$meso, "BNC1"), endo = PANEL$endo),
  without_KDR_BNC1 = list(meso = setdiff(PANEL$meso, "BNC1"), endo = setdiff(PANEL$endo, "KDR")))

ZB <- data.frame(stringsAsFactors = FALSE, rbind(
  c("E-MTAB-7485", "HPMC", "omental HPMC", "main",        "processed_data_eksp/exp_affy_A.csv"),
  c("E-MTAB-6351", "HPMC", "omental HPMC", "main",        "processed_data_eksp/exp_agilent_B_6351.csv"),
  c("GSE121372",   "HPMC", "omental HPMC", "main",        "processed_data_eksp/exp_illumina_GSE121372.csv"),
  c("GSE92453",    "HPMC", "omental HPMC", "main",        "processed_data_eksp/exp_agilent_ARM5_GSE92453.csv"),
  c("GSE146955",   "HPMC", "omental HPMC", "main",        "processed_data_eksp/exp_rnaseq_ARM7.csv"),
  c("GSE87295",    "Endo", "HUVEC",        "main",        "processed_data/exp_illumina_ARM10_GSE87295.csv"),
  c("GSE116428",   "Endo", "HUVEC",        "main",        "processed_data/exp_rnaseq_ARM11_GSE116428.csv"),
  c("GSE219078",   "Endo", "HDMEC",        "main",        "processed_data/exp_rnaseq_ARM13_GSE219078.csv"),
  c("E-MEXP-455",  "Endo", "BEC (ex vivo)", "exvivo",     "processed_data/exp_affy_ARM12_E-MEXP-455.csv"),
  c("E-MTAB-7793", "HPMC", "omental HPMC", "sensitivity", "processed_data_eksp/exp_affy_ARM6_E-MTAB-7793.csv"),
  c("GSE92454",    "HPMC", "omental HPMC", "sensitivity", "processed_data_eksp/exp_agilent_ARM4_GSE92454.csv"),
  c("Kawka2024",   "HPMC", "omental HPMC", "main",        "sequencing_and_array/DEG_HPMC_sequencing_and_array_data_raw/A_way/Kawka_all_n=4.xlsx")))
names(ZB) <- c("study", "type", "cells", "role", "file")
KAWKA_KOLUMNY <- c("X01.KAWKA.GRUDZIEN.ga.cel", "X05.KAWKA.GRUDZIEN.ga.cel", "X09.KAWKA.GRUDZIEN_1.ga.cel", "KX1.ga.cel")

read_log2 <- function(f) {
  if (grepl("\\.xlsx$", f)) {
    x <- read.xlsx(f, sheet = 1, check.names = FALSE)
    m <- sapply(KAWKA_KOLUMNY, function(k) as.numeric(x[[k]])); sym <- as.character(x$SYMBOL)
    ok <- !is.na(sym) & sym != "" & rowSums(is.na(m)) == 0
    m <- rowsum(m[ok, , drop = FALSE], sym[ok]) / as.vector(table(sym[ok])[sort(unique(sym[ok]))])
    colnames(m) <- c("young_01", "young_05", "young_09", "young_KX1"); return(m)
  }
  x <- read.csv(f, check.names = FALSE, stringsAsFactors = FALSE)
  sym <- if ("SYMBOL" %in% names(x)) x$SYMBOL else as.character(x[[1]])
  num <- vapply(x, is.numeric, logical(1)); num[names(x) == "SYMBOL"] <- FALSE
  m <- as.matrix(x[, num, drop = FALSE]); m[!is.finite(m)] <- NA
  keep <- !is.na(sym) & sym != "" & !duplicated(sym)
  m <- m[keep, , drop = FALSE]; rownames(m) <- sym[keep]
  if (max(m, na.rm = TRUE) > 100) m <- log2(m + 1)
  m
}
ZB$path <- vapply(ZB$file, wybierz_plik, "", USE.NAMES = FALSE)
if (!file.exists(PLIK_GSE116428)) stop("Brak macierzy GSE116428 z 16 kontrolami: ", PLIK_GSE116428,
  "\nNajpierw uruchom: gse116428_z_wykluczona.R, potem rnaseq_z_zerami.R", call. = FALSE)
ZB$path[ZB$study == "GSE116428"] <- PLIK_GSE116428
cat("GSE116428 wczytany z:", PLIK_GSE116428, "\n")
brak <- ZB$study[!file.exists(ZB$path)]
if (length(brak)) stop("Brak plików: ", paste(brak, collapse = ", "), call. = FALSE)
DANE <- setNames(lapply(ZB$path, read_log2), ZB$study)
if (ncol(DANE$GSE121372) > 1) {
  k <- grep(GSE121372_KOLUMNA, colnames(DANE$GSE121372)); stopifnot(length(k) == 1)
  DANE$GSE121372 <- DANE$GSE121372[, k, drop = FALSE]
}
zmierzone <- function(m) rownames(m)[rowSums(is.na(m)) == 0]

## ---------------- linijki (zestawy genów do średniej i SD) ----------------
LIN_12 <- Reduce(intersect, lapply(DANE, zmierzone))                                    # GŁÓWNA: wszystkie 12, z Kawką
LIN_11 <- Reduce(intersect, lapply(DANE[setdiff(names(DANE), "Kawka2024")], zmierzone)) # wrażliwość: bez Kawki
cat(sprintf("Linijka główna: %d genów zmierzonych we wszystkich 12 zbiorach (z Kawką)\n", length(LIN_12)))
cat(sprintf("Linijka wrażliwości: %d genów wspólnych dla 11 zbiorów publicznych\n", length(LIN_11)))

geny_panelu <- unique(unlist(PANEL))
brak_p <- geny_panelu[!geny_panelu %in% LIN_12]
if (length(brak_p)) stop("Gen panelu nie jest zmierzony we wszystkich 12 zbiorach: ", paste(brak_p, collapse = ", "), call. = FALSE)
cat("Wszystkie geny panelu zmierzone w 12 z 12 zbiorów:", paste(geny_panelu, collapse = ", "), "\n")

## ---------------- z-score genów panelu dla każdej próbki ----------------
## linijka 11: dla Kawki tylko część LIN_11 obecna w jej macierzy
ZG <- function(linijka_fun) do.call(rbind, lapply(ZB$study, function(s) {
  m <- DANE[[s]]; lin <- linijka_fun(s, m)
  mu <- colMeans(m[lin, , drop = FALSE]); sdv <- apply(m[lin, , drop = FALSE], 2, sd)
  z <- sweep(sweep(m[geny_panelu, , drop = FALSE], 2, mu), 2, sdv, "/")
  data.frame(study = s, sample = colnames(m), genes_in_ruler = length(lin), t(z), check.names = FALSE, stringsAsFactors = FALSE)
}))
Z12 <- ZG(function(s, m) LIN_12)
Z11 <- ZG(function(s, m) intersect(LIN_11, zmierzone(m)))
INFO <- ZB[match(Z12$study, ZB$study), c("type", "cells", "role")]
QC_STATUS <- ifelse(Z12$sample %in% names(QC_WYKLUCZONE), QC_WYKLUCZONE[Z12$sample], "passed")
QC_OK <- QC_STATUS == "passed"
brak_qc <- setdiff(names(QC_WYKLUCZONE), Z12$sample)
if (length(brak_qc)) warning("Próbki wykluczone w QC, których nie ma w danych: ", paste(brak_qc, collapse = ", "))
cat(sprintf("Próbek w tabeli tożsamości: %d (w tym wykluczonych w QC: %d)\n", nrow(Z12), sum(!QC_OK)))

ocena <- function(Z, pan, ref = QC_OK) {   # mediany typu tylko z próbek po QC
  meso <- rowMeans(Z[, pan$meso, drop = FALSE]); endo <- rowMeans(Z[, pan$endo, drop = FALSE])
  own <- ifelse(INFO$type == "HPMC", meso, endo); oth <- ifelse(INFO$type == "HPMC", endo, meso)
  mg <- own - oth
  med <- tapply(own[ref], INFO$type[ref], median); d <- med[INFO$type] - own
  flag <- ifelse(mg <= 0, "IDENTITY FAILED", ifelse(d > PROG_NIEDOBOR, "LOW MARKERS (warning only)", "ok"))
  data.frame(meso_score = meso, endo_score = endo, identity_margin = mg, deficit_vs_type_median = as.vector(d), flag = flag)
}
GL <- ocena(Z12, PANEL)                                                        # wersja główna
WRZ <- list(ruler_9404_without_Kawka = ocena(Z11, PANEL, ref = QC_OK & Z11$study != "Kawka2024"))
for (v in setdiff(names(WARIANTY_PANELU), "main")) WRZ[[paste0("panel_", v)]] <- ocena(Z12, WARIANTY_PANELU[[v]])

WYN <- cbind(Z12[, c("study", "sample")], INFO, qc_status = QC_STATUS, GL)
for (v in names(WRZ)) WYN[[paste0("flag_", v)]] <- WRZ[[v]]$flag
num <- c("meso_score", "endo_score", "identity_margin", "deficit_vs_type_median")
WYN[num] <- lapply(WYN[num], round, 2)
WYN <- WYN[order(WYN$type != "HPMC", WYN$cells, WYN$study, WYN$sample), ]

GENZ <- cbind(Z12[, c("study", "sample")], INFO["cells"], round(Z12[, geny_panelu], 2), genes_in_ruler = Z12$genes_in_ruler)
GENZ <- GENZ[match(paste(WYN$study, WYN$sample), paste(GENZ$study, GENZ$sample)), ]

cat("\n=== Wersja główna: linijka z genów wspólnych dla 12 zbiorów, panel:", paste(PANEL$meso, collapse = ", "), "|", paste(PANEL$endo, collapse = ", "), "===\n")
print(WYN[, c("study", "sample", "cells", num, "flag")], row.names = FALSE)
cat("\nPróbki wykluczone w QC (w tabeli, poza medianami odniesienia):\n")
print(WYN[WYN$qc_status != "passed", c("study", "sample", "cells", num, "flag", "qc_status")], row.names = FALSE)
cat(sprintf("\nMediana wyniku własnego typu: HPMC %.2f, EC %.2f (próbki po QC, łącznie z Kawką)\n",
            median(WYN$meso_score[WYN$type == "HPMC" & WYN$qc_status == "passed"]), median(WYN$endo_score[WYN$type == "Endo" & WYN$qc_status == "passed"])))
cat("\nFlagi w wersji głównej:\n"); print(table(WYN$flag, WYN$type))
cat("\nZ-score pojedynczych genów panelu (wersja główna):\n"); print(GENZ, row.names = FALSE)
fl <- WYN[apply(WYN[, c("flag", grep("^flag_", names(WYN), value = TRUE))], 1, function(r) any(r != "ok")),
          c("study", "sample", "flag", grep("^flag_", names(WYN), value = TRUE))]
cat("\nPróbki oflagowane w którejkolwiek wersji:\n"); if (nrow(fl)) print(fl, row.names = FALSE) else cat("brak\n")

SET <- data.frame(item = c("ruler (main)", "ruler (sensitivity)", "mesothelial panel", "endothelial panel",
                           "score", "identity margin", "exclusion criterion", "warning only", "panel sensitivity variants"),
                  value = c(sprintf("%d genes measured in all 12 datasets, including Kawka et al. 2024; identical for every sample", length(LIN_12)),
                            sprintf("%d genes measured in the 11 public datasets (Kawka: the subset present in its matrix)", length(LIN_11)),
                            paste(PANEL$meso, collapse = ", "), paste(PANEL$endo, collapse = ", "),
                            "within-sample z = (log2 - mean of ruler genes) / SD of ruler genes; score = mean z of the panel genes of one cell type",
                            "own cell type score minus other cell type score (HPMC: mesothelial - endothelial; EC: endothelial - mesothelial)",
                            "identity margin <= 0 (IDENTITY FAILED)",
                            sprintf("own score more than %g SD below the median of all samples of the same type (LOW MARKERS)", PROG_NIEDOBOR),
                            "without KDR; without BNC1; without KDR and BNC1"))
SET <- rbind(SET, data.frame(item = "GSE116428 matrix", stringsAsFactors = FALSE,
  value = paste0(PLIK_GSE116428, " (all 16 controls, including GSM3231495, which was excluded in QC; the main analysis uses 15)")))
SET <- rbind(SET, data.frame(item = "bulk RNA-seq genes", stringsAsFactors = FALSE,
  value = "every gene in the Ensembl 112 annotation counted as measured; genes with zero counts in all libraries of a dataset kept with value 0 (rnaseq_z_zerami.R)"))
SET <- rbind(SET, data.frame(item = "samples excluded in QC", stringsAsFactors = FALSE,
  value = "shown in the table with their QC reason (column qc_status); not used for the type medians (column deficit_vs_type_median)"))
dir.create(OUT, showWarnings = FALSE)   # tworzony dopiero przy zapisie, więc przerwany przebieg nie zostawia pustego folderu
write.xlsx(list(per_sample = WYN, per_gene_z = GENZ, settings = SET), file.path(OUT, "cell_identity_all_samples.xlsx"), overwrite = TRUE)

## ---------------- rycina ----------------
KOL <- c("omental HPMC" = "#D55E00", "HUVEC" = "#0072B2", "HDMEC" = "#009E73", "BEC (ex vivo)" = "#CC79A7")
WYN$cells <- factor(WYN$cells, levels = names(KOL))
lab <- WYN[WYN$flag == "IDENTITY FAILED", ]
p <- ggplot(WYN, aes(meso_score, endo_score)) +
  geom_abline(slope = 1, intercept = 0, colour = "grey60", linetype = "dashed", linewidth = 0.5) +
  geom_point(aes(colour = cells, shape = study == "Kawka2024"), size = 2.6, alpha = 0.9) +
  geom_text_repel(data = lab, aes(label = paste0(sample, " (", study, ")")), size = 3, colour = "grey15", min.segment.length = 0) +
  scale_colour_manual(values = KOL, name = NULL, drop = FALSE) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 1), labels = c("public datasets", "Kawka et al. 2024"), name = NULL) +
  labs(x = paste0("Mesothelial marker score (mean within-sample z: ", paste(PANEL$meso, collapse = ", "), ")"),
       y = paste0("Endothelial marker score (mean within-sample z: ", paste(PANEL$endo, collapse = ", "), ")"),
       title = "Cell identity of all control samples",
       subtitle = sprintf("Same panel and same reference genes (%d measured in all 12 datasets) for every sample. HPMC are expected below the dashed line, EC above it.", length(LIN_12))) +
  theme_minimal(base_size = 11) + theme(panel.grid.minor = element_blank(), legend.position = "bottom", legend.box = "vertical",
                                        plot.title = element_text(face = "bold"), plot.subtitle = element_text(colour = "grey40", size = 9))
ggsave(file.path(OUT, "Figure_cell_identity_all_samples.pdf"), p, width = 8, height = 7.5)
ggsave(file.path(OUT, "Figure_cell_identity_all_samples.svg"), p, width = 8, height = 7.5, device = grDevices::svg)
cat("\nZapisano:", OUT, "\n")
