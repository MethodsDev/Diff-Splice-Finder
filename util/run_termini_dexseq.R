#!/usr/bin/env Rscript

# DEXSeq engine for DSF --feature termini --replicates pseudo --termini_engine dexseq.
#
# The test of LRAA's util/sc/site_usage/site_usage_dexseq.R (sites as DEXSeq's exon bins, genes as its groups;
# the approach of Sierra, Patrick et al. 2020, and SCAPE, Zhou et al. 2022), run per seed and per pair:
#   1. For each seed, every cell group's cells are dealt into --pseudoreps pseudo-replicates (set.seed(seed), groups
#      in LRAA's natural order), and DEXSeq is fitted on all groups at once: ~ sample + exon + cluster:exon vs
#      ~ sample + exon; estimateDispersions and testForDEU in --dispersion_parts fixed blocks (so results do not
#      depend on --cpu); perGeneQValue gives each gene's q.
#   2. A gene is screened in when q < --fdr in >= --min_stable_seeds seeds.
#   3. For each seed and each pair, a DEXSeq LRT on that pair's pseudo-replicates over the screened genes' sites,
#      with the dispersions of that seed's all-group fit (a pair has too few replicates to fit its own); BH within
#      the pair. A shuffled twin pools the pair's cells, deals the labels back at random (sizes kept; set.seed of the
#      pair's own seed) and then the pseudo-replicates, and is tested the same way with the same dispersions.
# Same cells, filter, deal and LRT as site_usage_dexseq.R, so a seed's p-values equal its pairwise p-values.
#
# Inputs are written by util/sc_termini.py; outputs:
#   <output>.genes.tsv     gene_key, q_seed<N>, n_seeds_significant, screened
#   <output>.pairs.tsv.gz  pair_id, seed, site_id, pvalue, padj, reads_A, gene_reads_A, reads_B, gene_reads_B
#                          (reads of that seed's pseudo-replicates of each side)

suppressPackageStartupMessages({
    library(optparse)
    library(Matrix)
    library(data.table)
})

option_list <- list(
    make_option("--counts", type="character", help="sites x cells MatrixMarket, rows = --sites, columns = --cells"),
    make_option("--sites", type="character", help="site_id, gene_key (tested sites, matrix row order)"),
    make_option("--cells", type="character", help="barcode, group (matrix column order)"),
    make_option("--pairs", type="character", help="pair_id, cluster_A, cluster_B, shuffle (0/1)"),
    make_option("--pair_seeds", type="character", help="pair_id, seed, rng_seed (shuffled twins' label permutation)"),
    make_option("--seeds", type="character", default="1,2,3,4,5"),
    make_option("--pseudoreps", type="integer", default=3),
    make_option("--fdr", type="double", default=0.05),
    make_option("--min_stable_seeds", type="integer", default=4),
    make_option("--dispersion_parts", type="integer", default=8),
    make_option("--cpu", type="integer", default=1),
    make_option("--output", type="character")
)
args <- parse_args(OptionParser(option_list=option_list))
if (!requireNamespace("DEXSeq", quietly=TRUE)) {
    stop("The DEXSeq package is required for --termini_engine dexseq. Install it with: BiocManager::install(\"DEXSeq\")",
         call.=FALSE)
}
suppressPackageStartupMessages({
    library(DEXSeq)
    library(BiocParallel)
})

msg <- function(...) message(format(Sys.time(), "%H:%M:%S "), sprintf(...))
bp <- if (args$cpu > 1) MulticoreParam(args$cpu) else SerialParam()
bp_disp <- if (args$dispersion_parts > 1) MulticoreParam(args$dispersion_parts) else SerialParam()
seeds <- as.integer(strsplit(args$seeds, ",")[[1]])

counts <- as(readMM(args$counts), "CsparseMatrix")
sites <- fread(args$sites, sep="\t", colClasses="character")
cells <- fread(args$cells, sep="\t", colClasses="character")
pairs <- fread(args$pairs, sep="\t", colClasses=c(pair_id="integer", cluster_A="character", cluster_B="character",
                                                   shuffle="integer"))
pair_seeds <- fread(args$pair_seeds, sep="\t", colClasses=c(pair_id="integer", seed="integer", rng_seed="integer"))
rownames(counts) <- sites$site_id
colnames(counts) <- cells$barcode

# group order of site_usage_dexseq.R (it sets the deal): numeric labels (Cluster_ prefix ignored) by value, then the
# rest with digit runs compared as numbers and byte order otherwise
clusters <- cells[, unique(group)]
cluster_lab <- sub("^Cluster_", "", clusters)
cluster_num <- ifelse(grepl("^-?[0-9]+$", cluster_lab), suppressWarnings(as.numeric(cluster_lab)), NA_real_)
natural_name <- function(x) {
    m <- gregexpr("[0-9]+", x)
    regmatches(x, m) <- lapply(regmatches(x, m), function(d) paste0(strrep("0", pmax(0, 20 - nchar(d))), d))
    x
}
clusters <- clusters[order(is.na(cluster_num), cluster_num, natural_name(cluster_lab), method="radix")]

# site order of site_usage_dexseq.R (sites grouped by gene, genes in order of first appearance): the dispersion
# blocks follow the row order
sites <- sites[, .SD, by=gene_key][, .(site_id, gene_key)]
sites[, feature_tag := paste0("s", .I)]
sites[, group_tag := paste0("g", match(gene_key, unique(gene_key)))]
site_of_tag <- setNames(sites$site_id, sites$feature_tag)
gene_of_tag <- setNames(sites$gene_key, sites$group_tag)
counts <- counts[sites$site_id, , drop=FALSE]
msg("%d sites in %d genes, %d cells in %d groups; seeds %s", nrow(sites), uniqueN(sites$gene_key), nrow(cells),
    length(clusters), args$seeds)

pseudobulk <- function(m, groups) {
    g <- factor(groups, levels=unique(groups))
    ind <- sparseMatrix(i=seq_along(g), j=as.integer(g), x=1, dims=c(length(g), nlevels(g)),
                        dimnames=list(NULL, levels(g)))
    pb <- round(as.matrix(m %*% ind))
    storage.mode(pb) <- "integer"
    pb
}

run_dexseq <- function(cm, sample_clusters) {
    sample_data <- data.frame(row.names=colnames(cm), cluster=factor(sample_clusters, levels=unique(sample_clusters)))
    dxd <- DEXSeqDataSet(cm, sample_data, design=~sample + exon + cluster:exon,
                         featureID=sites$feature_tag[match(rownames(cm), sites$site_id)],
                         groupID=sites$group_tag[match(rownames(cm), sites$site_id)])
    tryCatch(estimateSizeFactors(dxd), error=function(e) {
        # no site without a zero in some replicate (only with very few genes): DESeq2's poscounts
        cts <- featureCounts(dxd)
        geo <- apply(cts, 1, function(x) if (all(x == 0)) 0 else exp(sum(log(x[x > 0])) / length(x)))
        sizeFactors(dxd) <- DESeq2::estimateSizeFactorsForMatrix(cts, geoMeans=geo)
        dxd
    })
}

## ---- 1. all-group fit per seed

fits <- list()
gene_q <- list()
for (seed in seeds) {
    set.seed(seed)
    rep_of <- integer(nrow(cells))
    for (cl in clusters) {
        idx <- which(cells$group == cl)
        rep_of[idx] <- sample(rep_len(seq_len(args$pseudoreps), length(idx)))
    }
    pb <- pseudobulk(counts, paste0(cells$group, ".r", rep_of))
    pb <- pb[, order(match(sub("\\.r[0-9]+$", "", colnames(pb)), clusters), colnames(pb)), drop=FALSE]
    dxd <- run_dexseq(pb, sub("\\.r[0-9]+$", "", colnames(pb)))
    dxd <- estimateDispersions(dxd, BPPARAM=bp_disp)
    dxd <- testForDEU(dxd, BPPARAM=bp_disp)
    res <- DEXSeqResults(dxd, independentFiltering=FALSE)
    q <- perGeneQValue(res)
    names(q) <- gene_of_tag[names(q)]
    gene_q[[as.character(seed)]] <- q
    fits[[as.character(seed)]] <- list(pb=pb, disp=setNames(mcols(dxd)$dispersion, as.character(mcols(dxd)$featureID)))
    msg("seed %d: %d of %d genes at q < %g", seed, sum(q < args$fdr, na.rm=TRUE), length(q), args$fdr)
    rm(dxd, res)
    gc()
}

genes <- data.table(gene_key=unique(sites$gene_key))
for (seed in seeds) genes[, (paste0("q_seed", seed)) := gene_q[[as.character(seed)]][gene_key]]
qcols <- paste0("q_seed", seeds)
genes[, n_seeds_significant := rowSums(as.matrix(.SD) < args$fdr, na.rm=TRUE), .SDcols=qcols]
genes[, screened := n_seeds_significant >= args$min_stable_seeds]
fwrite(genes, paste0(args$output, ".genes.tsv"), sep="\t")
screened_sites <- sites[gene_key %in% genes[screened == TRUE, gene_key], site_id]
msg("gene screen (q < %g in >= %d seeds): %d of %d genes, %d sites", args$fdr, args$min_stable_seeds,
    sum(genes$screened), nrow(genes), length(screened_sites))

## ---- 3. pairwise LRTs per seed and pair

empty <- data.table(pair_id=integer(), seed=integer(), site_id=character(), pvalue=numeric(), padj=numeric(),
                    reads_A=numeric(), gene_reads_A=numeric(), reads_B=numeric(), gene_reads_B=numeric())
side_sums <- function(cm, side_cols) {
    y <- rowSums(cm[, side_cols, drop=FALSE])
    g <- ave(y, sites$gene_key[match(rownames(cm), sites$site_id)], FUN=sum)
    list(y=y, g=g)
}
out <- list(empty)
if (length(screened_sites)) {
    for (seed in seeds) {
        fit <- fits[[as.character(seed)]]
        this_seed <- seed
        sample_cluster <- sub("\\.r[0-9]+$", "", colnames(fit$pb))
        res <- bplapply(seq_len(nrow(pairs)), function(i) {
            pr <- c(pairs$cluster_A[i], pairs$cluster_B[i])
            if (pairs$shuffle[i] == 1L) {
                set.seed(pair_seeds[pair_id == pairs$pair_id[i] & seed == this_seed, rng_seed])
                idx <- which(cells$group %in% pr)
                n_a <- sum(cells$group[idx] == pr[1])
                lab <- c(rep(pr[1], n_a), rep(pr[2], length(idx) - n_a))[sample(length(idx))]
                rep_of <- integer(length(idx))
                for (cl in pr) {
                    j <- which(lab == cl)
                    rep_of[j] <- sample(rep_len(seq_len(args$pseudoreps), length(j)))
                }
                cm <- pseudobulk(counts[screened_sites, idx, drop=FALSE], paste0(lab, ".r", rep_of))
                cm <- cm[, order(match(sub("\\.r[0-9]+$", "", colnames(cm)), pr), colnames(cm)), drop=FALSE]
            } else {
                cols <- sample_cluster %in% pr
                cm <- fit$pb[screened_sites, cols, drop=FALSE]
                cm <- cm[, order(match(sample_cluster[cols], pr)), drop=FALSE]
            }
            side <- sub("\\.r[0-9]+$", "", colnames(cm))
            pd <- run_dexseq(cm, side)
            dispersions(pd) <- fit$disp[as.character(mcols(pd)$featureID)]
            pd <- testForDEU(pd)
            r <- DEXSeqResults(pd, independentFiltering=FALSE)
            sid <- site_of_tag[r$featureID]
            a <- side_sums(cm, side == pr[1])
            b <- side_sums(cm, side == pr[2])
            data.table(pair_id=pairs$pair_id[i], seed=seed, site_id=sid, pvalue=r$pvalue,
                       padj=p.adjust(r$pvalue, method="BH"),
                       reads_A=a$y[sid], gene_reads_A=a$g[sid], reads_B=b$y[sid], gene_reads_B=b$g[sid])
        }, BPPARAM=bp)
        out <- c(out, res)
        msg("seed %d: %d pairwise contrasts", seed, nrow(pairs))
    }
}
fwrite(rbindlist(out), paste0(args$output, ".pairs.tsv.gz"), sep="\t")
msg("done")
