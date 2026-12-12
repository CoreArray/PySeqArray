#######################################################################
#
# Create the reference values of the tests from the R package SeqArray
#
#   Rscript tools/make_golden.R
#
# It should be run in the root folder of the repository; it requires the R
# packages gdsfmt and SeqArray, and writes
#   tests/data/small.vcf.gz   a small VCF file with missing genotypes,
#                             multi-allelic sites, and variable-length INFO
#                             and FORMAT fields
#   tests/data/small.gds      the SeqArray GDS file of small.vcf.gz
#   tests/data/golden.gds     the reference values, used in tests/
#
# The values in golden.gds are stored as they are in R:
#   - an index starts from 1
#   - the dimension of an array is reversed in Python
#   - NA of integer or logical is -2147483648, NA of character is "<NA>"
#   - a list of vectors is stored as 'NAME@length' and 'NAME@data'
#   - '/' in a variable name is replaced by '~'
#

suppressPackageStartupMessages({
	library(gdsfmt)
	library(SeqArray)
})

data_dir <- file.path("pyseqarray", "data")
test_dir <- file.path("tests", "data")
stopifnot(dir.exists(data_dir), dir.exists(test_dir))

cat("SeqArray", as.character(packageVersion("SeqArray")),
	"gdsfmt", as.character(packageVersion("gdsfmt")), "\n")


#######################################################################
# A small VCF file

make_vcf <- function(fn)
{
	set.seed(2026)
	nsamp <- 24L
	samp <- sprintf("S%02d", seq_len(nsamp))
	chr <- c(rep("1", 60L), rep("2", 45L), rep("X", 30L), rep("MT", 12L))
	nvar <- length(chr)
	# positions, with duplicates within a chromosome
	pos <- unlist(lapply(split(seq_len(nvar), factor(chr, unique(chr))),
		function(i) sort(sample.int(5000L, length(i), replace=TRUE)) * 7L))
	pos[c(11L, 12L)] <- pos[10L]
	pos[71L] <- pos[70L]
	# the number of alternative alleles
	nalt <- sample(c(1L, 2L, 3L, 4L, 6L), nvar, replace=TRUE,
		prob=c(0.70, 0.12, 0.08, 0.06, 0.04))
	nalt[c(1L, 2L, 3L)] <- 1L
	nalt[nvar] <- 70L    # genotypes can not be stored in a byte
	nalt[nvar - 5L] <- 20L

	hd <- c(
		"##fileformat=VCFv4.2",
		"##FILTER=<ID=PASS,Description=\"All filters passed\">",
		"##FILTER=<ID=q10,Description=\"Quality below 10\">",
		"##FILTER=<ID=s50,Description=\"Less than 50% of samples have data\">",
		"##INFO=<ID=NS,Number=1,Type=Integer,Description=\"Number of samples with data\">",
		"##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total depth\">",
		"##INFO=<ID=AF,Number=A,Type=Float,Description=\"Allele frequency\">",
		"##INFO=<ID=AC,Number=A,Type=Integer,Description=\"Allele count\">",
		"##INFO=<ID=AA,Number=1,Type=String,Description=\"Ancestral allele\">",
		"##INFO=<ID=DB,Number=0,Type=Flag,Description=\"dbSNP membership\">",
		"##INFO=<ID=VT,Number=.,Type=String,Description=\"Variant types\">",
		"##INFO=<ID=MQ,Number=1,Type=Float,Description=\"Mapping quality\">",
		"##INFO=<ID=CI,Number=2,Type=Integer,Description=\"Confidence interval\">",
		"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">",
		"##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Read depth\">",
		"##FORMAT=<ID=GQ,Number=1,Type=Float,Description=\"Genotype quality\">",
		"##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allelic depths\">",
		"##FORMAT=<ID=HQ,Number=2,Type=Integer,Description=\"Haplotype quality\">",
		"##FORMAT=<ID=FT,Number=1,Type=String,Description=\"Genotype filter\">",
		"##contig=<ID=1,length=40000>", "##contig=<ID=2,length=40000>",
		"##contig=<ID=X,length=40000>", "##contig=<ID=MT,length=40000>",
		paste(c("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER",
			"INFO", "FORMAT", samp), collapse="\t"))

	lines <- character(nvar)
	nuc <- c("A", "C", "G", "T")
	for (i in seq_len(nvar))
	{
		na <- nalt[i]
		ref <- sample(nuc, 1L)
		if (na <= 3L)
			alt <- sample(setdiff(nuc, ref), na)
		else {
			# insertions: the digits of k (base 4) as nucleotides
			alt <- paste0(ref, vapply(seq_len(na), function(k)
			{
				d <- integer()
				while (k > 0L) { d <- c(k %% 4L, d); k <- k %/% 4L }
				paste(nuc[d + 1L], collapse="")
			}, ""))
		}
		stopifnot(!anyDuplicated(alt), length(alt) == na)
		# ID, QUAL and FILTER
		id <- if (runif(1L) < 0.1) "." else sprintf("rs%d", 1000L + i)
		if (i == 20L) id <- "rs1019"    # a duplicated ID
		qual <- if (runif(1L) < 0.1) "." else
			format(round(runif(1L, 5, 200), 1L), nsmall=1L)
		flt <- sample(c("PASS", "q10", "q10;s50", "."), 1L,
			prob=c(0.75, 0.1, 0.1, 0.05))
		# genotypes
		p <- rev(sort(runif(na + 1L)))^2; p <- p / sum(p)
		a1 <- sample.int(na + 1L, nsamp, replace=TRUE, prob=p) - 1L
		a2 <- sample.int(na + 1L, nsamp, replace=TRUE, prob=p) - 1L
		miss <- runif(nsamp) < 0.06
		part <- runif(nsamp) < 0.02
		if (i == 2L) miss[] <- TRUE    # all genotypes are missing
		if (i == 3L) { a1[] <- 0L; a2[] <- 0L }    # monomorphic
		s1 <- ifelse(miss, ".", a1)
		s2 <- ifelse(miss | part, ".", a2)
		sep <- ifelse(runif(nsamp) < 0.5, "|", "/")
		gt <- paste0(s1, sep, s2)
		# FORMAT
		dp <- ifelse(miss | (runif(nsamp) < 0.05), ".",
			sample.int(60L, nsamp, replace=TRUE))
		gq <- ifelse(miss | (runif(nsamp) < 0.05), ".",
			format(round(runif(nsamp, 0, 99), 1L), nsmall=1L, trim=TRUE))
		ad <- vapply(seq_len(nsamp), function(k)
			if (miss[k] || runif(1L) < 0.1) "." else
				paste(sample.int(30L, na + 1L, replace=TRUE) - 1L,
					collapse=","), "")
		hq <- ifelse(runif(nsamp) < 0.2, ".,.",
			paste(sample.int(50L, nsamp, replace=TRUE),
				sample.int(50L, nsamp, replace=TRUE), sep=","))
		ft <- sample(c("PASS", "low", "."), nsamp, replace=TRUE,
			prob=c(0.8, 0.15, 0.05))
		fmt <- paste(gt, dp, gq, ad, hq, ft, sep=":")
		# INFO
		ac <- vapply(seq_len(na), function(k)
			sum(a1[!miss] == k) + sum(a2[!(miss | part)] == k), 0L)
		an <- sum(!miss) + sum(!(miss | part))
		info <- c(
			sprintf("NS=%d", sum(!miss)),
			if (runif(1L) < 0.9) sprintf("DP=%d", sample.int(2000L, 1L)),
			paste0("AF=", paste(format(round(ac / max(an, 1L), 4L),
				trim=TRUE), collapse=",")),
			paste0("AC=", paste(ac, collapse=",")),
			if (runif(1L) < 0.8) paste0("AA=", sample(nuc, 1L)),
			if (runif(1L) < 0.4) "DB",
			{
				k <- sample(0:3, 1L, prob=c(0.3, 0.4, 0.2, 0.1))
				if (k > 0L) paste0("VT=", paste(sample(
					c("SNP", "INDEL", "SV", "MNP"), k), collapse=","))
			},
			sprintf("MQ=%.2f", runif(1L, 20, 60)),
			if (runif(1L) < 0.7) sprintf("CI=%d,%d", sample.int(50L, 1L),
				50L + sample.int(50L, 1L)))
		lines[i] <- paste(c(chr[i], pos[i], id, ref, paste(alt, collapse=","),
			qual, flt, paste(info, collapse=";"), "GT:DP:GQ:AD:HQ:FT", fmt),
			collapse="\t")
	}
	con <- gzfile(fn, "wb")
	writeLines(c(hd, lines), con, sep="\n")
	close(con)
	invisible()
}

vcf_fn <- file.path(test_dir, "small.vcf.gz")
small_fn <- file.path(test_dir, "small.gds")
if (!file.exists(vcf_fn)) make_vcf(vcf_fn)
unlink(small_fn, force=TRUE)
seqVCF2GDS(vcf_fn, small_fn, storage.option="LZMA_RA", parallel=FALSE,
	verbose=FALSE)


#######################################################################
# Reference values

gold_fn <- file.path(test_dir, "golden.gds")
unlink(gold_fn, force=TRUE)
gold <- createfn.gds(gold_fn)
put.attr.gdsn(gold$root, "SeqArray", as.character(packageVersion("SeqArray")))
put.attr.gdsn(gold$root, "gdsfmt", as.character(packageVersion("gdsfmt")))

# store a value
put <- function(node, key, val)
{
	key <- gsub("/", "~", key, fixed=TRUE)
	if (inherits(val, "SeqVarDataList") ||
		(is.list(val) && identical(names(val), c("length", "data"))))
	{
		put(node, paste0(key, "@length"), val$length)
		put(node, paste0(key, "@data"), val$data)
		return(invisible())
	}
	if (is.data.frame(val))
	{
		for (nm in names(val)) put(node, paste0(key, "@", nm), val[[nm]])
		return(invisible())
	}
	if (is.list(val))
	{
		put(node, paste0(key, "@length"), lengths(val))
		put(node, paste0(key, "@data"), unlist(val))
		return(invisible())
	}
	if (is.factor(val)) val <- as.character(val)
	if (is.logical(val))
	{
		dm <- dim(val); val <- as.integer(val); dim(val) <- dm
	}
	if (is.character(val)) val[is.na(val)] <- "<NA>"
	if (is.null(val)) val <- integer()
	dimnames(val) <- NULL; names(val) <- NULL
	add.gdsn(node, key, val, compress="LZMA_RA", closezip=TRUE)
	invisible()
}

# the first alternative allele
first_alt <- function(f)
	sub(",.*$", "", seqGetData(f, "$alt"))


## the variables of seqGetData()

vars_common <- c("sample.id", "variant.id", "position", "chromosome",
	"allele", "annotation/id", "annotation/qual", "annotation/filter",
	"$num_allele", "$ref", "$alt", "$chrom_pos", "$chrom_pos2",
	"$chrom_pos_allele", "$variant_index", "$sample_index")
vars_geno <- c("genotype", "phase", "$dosage", "$dosage_alt", "$dosage_alt2",
	"@genotype")

files <- list(
	kg = list(fn="1KG_phase1_release_v3_chr22.gds", dir=data_dir, geno=TRUE,
		big=TRUE, p_samp=0.08, p_var=0.02,
		vars=c("sample.annotation/Population", "sample.annotation/Gender")),
	ceu = list(fn="CEU_Exon.gds", dir=data_dir, geno=TRUE, big=FALSE,
		p_samp=0.5, p_var=0.3, skip_all="annotation/format/DP",
		vars=c(paste0("annotation/info/", c("AA", "AC", "AN", "DP", "HM2",
			"HM3", "OR", "GP", "BN")), "annotation/info/@AA",
			"annotation/format/DP", "sample.annotation/family")),
	ds = list(fn="Imputed_dosages.gds", dir=data_dir, geno=FALSE, big=FALSE,
		p_samp=0.4, p_var=0.5, vars="annotation/format/DS"),
	small = list(fn="small.gds", dir=test_dir, geno=TRUE, big=FALSE,
		p_samp=0.6, p_var=0.5,
		vars=c(paste0("annotation/info/", c("NS", "DP", "AF", "AC", "AA",
			"DB", "VT", "MQ", "CI")), "annotation/info/@VT",
			paste0("annotation/format/", c("DP", "GQ", "AD", "HQ", "FT")),
			"annotation/format/@AD"))
)

set.seed(1000)

for (fk in names(files))
{
	z <- files[[fk]]
	f <- seqOpen(file.path(z$dir, z$fn))
	dm <- SeqArray:::.dim(f)
	for (ck in c("all", "sub"))
	{
		cat("    ", fk, "_", ck, "\n", sep="")
		nd <- addfolder.gdsn(gold, paste0(fk, "_", ck))
		if (ck == "sub")
		{
			ssel <- runif(dm[2L]) < z$p_samp
			vsel <- runif(dm[3L]) < z$p_var
			if (fk == "small")
				vsel[dm[3L]] <- FALSE    # so that genotypes are in bytes
			seqSetFilter(f, sample.sel=ssel, variant.sel=vsel, verbose=FALSE)
		} else {
			seqResetFilter(f, verbose=FALSE)
			ssel <- rep(TRUE, dm[2L]); vsel <- rep(TRUE, dm[3L])
		}
		put(nd, "sample_sel", ssel)
		put(nd, "variant_sel", vsel)
		n <- sum(vsel)

		if (z$big && ck == "all")
		{
			# only a few statistics for all variants of a large file
			put(nd, "af_ref", seqAlleleFreq(f))
			put(nd, "ac_idx1", seqAlleleCount(f, 1L))
			put(nd, "miss_samp", seqMissing(f, FALSE))
			put(nd, "afm_10", seqGetAF_AC_Missing(f, minor=TRUE, ns=TRUE))
			seqFilterPush(f)
			seqSetFilterCond(f, maf=0.05, mac=2L, missing.rate=0.1,
				verbose=FALSE)
			put(nd, "cond_1", seqGetData(f, "$variant_index"))
			seqFilterPop(f)
			next
		}

		# seqGetData()
		vn <- c(vars_common, z$vars, if (z$geno) vars_geno)
		if (ck == "all") vn <- setdiff(vn, z$skip_all)
		for (nm in vn)
			put(nd, nm, seqGetData(f, nm))
		v <- seqGetData(f, "$chromosome")
		put(nd, "$chromosome@values", as.character(S4Vectors::runValue(v)))
		put(nd, "$chromosome@lengths", S4Vectors::runLength(v))
		# without padding NA, and a list
		if (fk %in% c("ceu", "small"))
		{
			for (nm in paste0("annotation/info/", c("AA", "DP")))
				put(nd, paste0(nm, "#nopad"), seqGetData(f, nm, .padNA=FALSE))
		}
		if (fk == "small")
		{
			for (nm in c("annotation/format/DP", "annotation/format/HQ"))
				put(nd, paste0(nm, "#nopad"), seqGetData(f, nm, .padNA=FALSE))
		}

		# allele frequencies and counts
		idxv <- rep_len(c(0L, 1L, 1L, 2L), n)
		alt1 <- first_alt(f)
		put(nd, "idxv", idxv)
		put(nd, "alt1", alt1)
		for (fc in c("af", "ac"))
		{
			FUN <- if (fc == "af") seqAlleleFreq else seqAlleleCount
			put(nd, paste0(fc, "_ref"), FUN(f))
			put(nd, paste0(fc, "_minor"), FUN(f, minor=TRUE))
			put(nd, paste0(fc, "_idx1"), FUN(f, 1L))
			put(nd, paste0(fc, "_idx1_minor"), FUN(f, 1L, minor=TRUE))
			put(nd, paste0(fc, "_idxv"), FUN(f, idxv))
			put(nd, paste0(fc, "_str"), FUN(f, alt1))
			if (z$geno)
				put(nd, paste0(fc, "_list"), FUN(f, NULL))
		}

		# missing rates
		put(nd, "miss_var", seqMissing(f, TRUE))
		put(nd, "miss_samp", seqMissing(f, FALSE))
		v <- seqMissing(f, NA)
		put(nd, "miss_both_var", v$variant)
		put(nd, "miss_both_samp", v$sample)

		# AF, AC and missing rates
		for (minor in c(FALSE, TRUE))
		{
			for (alt in c(FALSE, TRUE))
			{
				put(nd, sprintf("afm_%d%d", minor, alt),
					seqGetAF_AC_Missing(f, minor=minor, alt=alt, ns=TRUE))
			}
		}

		# seqApply() and seqBlockApply()
		if (z$geno)
		{
			put(nd, "apply_n1", seqApply(f, "genotype",
				function(x) sum(x == 1L, na.rm=TRUE), as.is="integer"))
			put(nd, "apply_idx", seqApply(f, c("genotype", "$num_allele"),
				function(i, x) i * 10 + x[[2L]] + sum(is.na(x[[1L]])),
				as.is="double", var.index="absolute"))
			put(nd, "bapply_sum", seqBlockApply(f, "$dosage_alt",
				function(x) colSums(x, na.rm=TRUE), as.is="unlist", bsize=7L))
			put(nd, "bapply_idx", seqBlockApply(f, c("position", "$num_allele"),
				function(i, x) c(i, length(x[[1L]]), sum(x[[2L]])),
				as.is="unlist", var.index="relative", bsize=13L))
		}

		# seqSetFilterCond()
		seqFilterPush(f)
		seqSetFilterCond(f, maf=0.05, mac=2L, missing.rate=0.1, verbose=FALSE)
		put(nd, "cond_1", seqGetData(f, "$variant_index"))
		seqFilterPop(f)
		seqFilterPush(f)
		seqSetFilterCond(f, maf=c(0.01, 0.3), mac=c(1L, 40L),
			missing.rate=NaN, verbose=FALSE)
		put(nd, "cond_2", seqGetData(f, "$variant_index"))
		seqFilterPop(f)
	}
	seqClose(f)
}


## filters

flt <- function(f, nd, key)
{
	# the indices of selected samples and variants
	put(nd, paste0(key, "@samp"), seqGetData(f, "$sample_index"))
	put(nd, paste0(key, "@var"), seqGetData(f, "$variant_index"))
}

for (fk in c("ceu", "small"))
{
	z <- files[[fk]]
	f <- seqOpen(file.path(z$dir, z$fn))
	nd <- addfolder.gdsn(gold, paste0(fk, "_filter"))
	cat("    ", fk, "_filter\n", sep="")
	samp.id <- seqGetData(f, "sample.id")
	var.id <- seqGetData(f, "variant.id")
	chr <- seqGetData(f, "chromosome")
	pos <- seqGetData(f, "position")
	ref <- seqGetData(f, "$ref")
	alt <- seqGetData(f, "$alt")
	annot <- seqGetData(f, "annotation/id")
	nsamp <- length(samp.id); nvar <- length(var.id)

	# seqSetFilter() with IDs
	s_id <- samp.id[c(9L, 3L, 5L, 3L)]
	v_id <- var.id[c(40L, 7L, 21L, 99L)]
	put(nd, "id@samp_id", s_id); put(nd, "id@var_id", v_id)
	v <- seqSetFilter(f, sample.id=c(s_id, "unknown"), variant.id=c(v_id, -5L),
		ret.idx=TRUE, verbose=FALSE)
	flt(f, nd, "id")
	put(nd, "id@samp_idx", v$sample_idx); put(nd, "id@var_idx", v$variant_idx)

	# seqSetFilter() with indices, and intersect
	s_ii <- c(12L, 2L, 7L, 20L, 2L)
	v_ii <- c(100L, 30L, 31L, 5L, 64L, 30L)
	put(nd, "idx@samp_ii", s_ii); put(nd, "idx@var_ii", v_ii)
	v <- suppressWarnings(seqSetFilter(f, sample.sel=s_ii, variant.sel=v_ii,
		ret.idx=TRUE, verbose=FALSE))
	flt(f, nd, "idx")
	put(nd, "idx@samp_idx", v$sample_idx); put(nd, "idx@var_idx", v$variant_idx)
	seqSetFilter(f, sample.sel=c(3L, 1L), variant.sel=c(TRUE, FALSE, TRUE,
		TRUE, FALSE), action="intersect", warn=FALSE, verbose=FALSE)
	flt(f, nd, "idx_intersect")
	seqSetFilter(f, variant.sel=c(2L, 3L), action="push+intersect",
		verbose=FALSE)
	flt(f, nd, "idx_push")
	seqSetFilter(f, action="pop", verbose=FALSE)
	flt(f, nd, "idx_pop")

	# seqSetFilterChrom()
	chrs <- unique(chr)
	seqSetFilterChrom(f, chrs[c(2L, 1L)], verbose=FALSE)
	flt(f, nd, "chrom_1")
	seqSetFilterChrom(f, is.num=TRUE, verbose=FALSE)
	flt(f, nd, "chrom_num")
	seqSetFilterChrom(f, is.num=FALSE, verbose=FALSE)
	flt(f, nd, "chrom_nonnum")
	rg <- quantile(pos[chr == chrs[1L]], c(0.2, 0.6), type=1L, names=FALSE)
	rg2 <- quantile(pos[chr == chrs[2L]], c(0.5, 0.9), type=1L, names=FALSE)
	put(nd, "chrom_rg@chr", chrs[c(1L, 2L, 1L)])
	put(nd, "chrom_rg@from", c(rg[1L], rg2[1L], NA))
	put(nd, "chrom_rg@to", c(rg[2L], NA, rg[1L] - 1L))
	seqSetFilterChrom(f, chrs[c(1L, 2L, 1L)],
		from.bp=c(rg[1L], rg2[1L], NA), to.bp=c(rg[2L], NA, rg[1L] - 1L),
		verbose=FALSE)
	flt(f, nd, "chrom_rg")
	seqSetFilter(f, variant.sel=seq(1L, nvar, by=3L), verbose=FALSE)
	seqSetFilterChrom(f, chrs[1L], intersect=TRUE, verbose=FALSE)
	flt(f, nd, "chrom_intersect")
	seqResetFilter(f, verbose=FALSE)

	# seqSetFilterPos()
	ii <- c(50L, 3L, 11L, 12L, 70L, 110L, 3L, 100L)
	q_chr <- c(chr[ii], chrs[1L], "unknown")
	q_pos <- c(pos[ii], 1L, pos[5L])
	q_ref <- c(ref[ii], "A", ref[5L])
	q_alt <- c(alt[ii], "C", alt[5L])
	q_alt[2L] <- NA; q_ref[3L] <- NA; q_alt[5L] <- "ZZ"
	put(nd, "pos@chr", q_chr); put(nd, "pos@pos", q_pos)
	put(nd, "pos@ref", q_ref); put(nd, "pos@alt", q_alt)
	for (multi in c(TRUE, FALSE))
	{
		k <- paste0("pos_", as.integer(multi))
		v <- seqSetFilterPos(f, q_chr, q_pos, multi.pos=multi, ret.idx=TRUE,
			verbose=FALSE)
		flt(f, nd, k); put(nd, paste0(k, "@idx"), v)
		v <- seqSetFilterPos(f, q_chr, q_pos, q_ref, q_alt, multi.pos=multi,
			ret.idx=TRUE, verbose=FALSE)
		flt(f, nd, paste0(k, "_allele")); put(nd, paste0(k, "_allele@idx"), v)
	}
	# one chromosome, sorted or unsorted positions
	jj <- which(chr == chrs[1L])[c(4L, 9L, 10L, 30L)]
	v <- seqSetFilterPos(f, chrs[1L], pos[jj], ret.idx=TRUE, verbose=FALSE)
	flt(f, nd, "pos_sorted"); put(nd, "pos_sorted@idx", v)
	put(nd, "pos_sorted@pos", pos[jj])
	v <- seqSetFilterPos(f, chrs[1L], pos[rev(jj)], ret.idx=TRUE,
		verbose=FALSE)
	flt(f, nd, "pos_unsorted"); put(nd, "pos_unsorted@idx", v)
	seqSetFilter(f, variant.sel=seq(1L, nvar, by=2L), verbose=FALSE)
	v <- seqSetFilterPos(f, q_chr, q_pos, intersect=TRUE, ret.idx=TRUE,
		verbose=FALSE)
	flt(f, nd, "pos_intersect"); put(nd, "pos_intersect@idx", v)
	seqResetFilter(f, verbose=FALSE)

	# seqSetFilterAnnotID()
	q_id <- c(annot[c(33L, 8L, 19L)], "unknown", ".", annot[8L], NA)
	put(nd, "annot@id", q_id)
	v <- seqSetFilterAnnotID(f, q_id, ret.idx=TRUE, verbose=FALSE)
	flt(f, nd, "annot"); put(nd, "annot@idx", v)

	seqClose(f)
}


## variant units

# store the units without the names
put_unit <- function(nd, key, u)
{
	stopifnot(!anyNA(unlist(u$index)))
	for (nm in names(u$desp)) put(nd, paste0(key, "@", nm), u$desp[[nm]])
	put(nd, paste0(key, "@n"), lengths(u$index))
	put(nd, paste0(key, "@index"), unlist(u$index))
}

for (fk in c("ceu", "small"))
{
	z <- files[[fk]]
	f <- seqOpen(file.path(z$dir, z$fn))
	nd <- addfolder.gdsn(gold, paste0(fk, "_unit"))
	cat("    ", fk, "_unit\n", sep="")
	dm <- SeqArray:::.dim(f)
	# NOTE: the second variant of 'small' is excluded, since a missing MAF is
	#   not handled in seqUnitFilterCond() (SeqArray_1.55.1)
	ssel <- seq_len(dm[2L]) %% 2L == 1L
	vsel <- seq_len(dm[3L]) %% 5L != 2L
	seqSetFilter(f, sample.sel=ssel, variant.sel=vsel, verbose=FALSE)
	put(nd, "sample_sel", ssel); put(nd, "variant_sel", vsel)

	# seqUnitSlidingWindows(): overlapping windows, and windows with gaps
	w <- if (fk == "ceu") 50000L else 5000L
	put(nd, "win_size", w)
	u1 <- seqUnitSlidingWindows(f, w, w %/% 2L, verbose=FALSE)
	put_unit(nd, "win1", u1)
	u2 <- seqUnitSlidingWindows(f, w, w * 2L, win.start=w %/% 5L, verbose=FALSE)
	put_unit(nd, "win2", u2)
	# NOTE: the indices are all empty with 'dup.rm=FALSE' (SeqArray_1.55.1)
	if (fk == "small")
	{
		u <- seqUnitSlidingWindows(f, w, w %/% 2L, dup.rm=FALSE, verbose=FALSE)
		for (nm in names(u$desp)) put(nd, paste0("win3@", nm), u$desp[[nm]])
	}

	# seqUnitFilterCond()
	put_unit(nd, "cond1", seqUnitFilterCond(f, u1, maf=0.05, mac=2L,
		missing.rate=0.1, parallel=FALSE, verbose=FALSE))
	put_unit(nd, "cond2", seqUnitFilterCond(f, u1, maf=c(0.01, 0.3),
		mac=c(1L, 40L), minsize=3L, parallel=FALSE, verbose=FALSE))

	# seqUnitApply()
	u3 <- seqUnitSubset(u1, seq_len(min(100L, length(u1$index))))
	put(nd, "apply_n", length(u3$index))
	put(nd, "apply_dim", seqUnitApply(f, u3, "genotype", function(x) dim(x)[3L],
		as.is="unlist"))
	put(nd, "apply_dosage", seqUnitApply(f, u3, "$dosage_alt",
		function(x) sum(x, na.rm=TRUE), as.is="unlist"))
	put(nd, "apply_multi", seqUnitApply(f, u3, c("position", "$num_allele"),
		function(x, a) c(min(x[[1L]]), sum(x[[2L]]) + a), as.is="unlist", a=100L))
	put(nd, "apply_pos", seqUnitApply(f, u3, "position", function(x) x,
		as.is="list"))

	# seqUnitSubset(), seqUnitMerge()
	put_unit(nd, "subset", seqUnitSubset(u1, c(5L, 2L, 9L)))
	put_unit(nd, "merge", seqUnitMerge(u2, seqUnitSubset(u1, 1:3), u3))
	# seqUnitSetDiff(): with unique names
	g1 <- seqUnitCreate(list(a=1:10, b=8:20, c=30:32),
		data.frame(gene=c("a", "b", "c")))
	g2 <- seqUnitCreate(list(c=30:40, a=c(3L, 9L, 15L)),
		data.frame(gene=c("c", "a")))
	put_unit(nd, "setdiff0", seqUnitSetDiff(g1, g2, drop=FALSE))
	put_unit(nd, "setdiff1", seqUnitSetDiff(g1, g2, drop=TRUE))
	seqClose(f)
}

closefn.gds(gold)
cleanup.gds(gold_fn, verbose=FALSE)
cat("Done:", gold_fn, file.size(gold_fn), "bytes\n")
