// ===========================================================
//
// GetData.cpp: Get data from a SeqArray GDS file
//
// Copyright (C) 2015-2025    Xiuwen Zheng
//
// This file is part of SeqArray.
//
// SeqArray is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License Version 3 as
// published by the Free Software Foundation.
//
// SeqArray is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with SeqArray.
// If not, see <http://www.gnu.org/licenses/>.

#include "Index.h"
#include "ReadByVariant.h"


namespace SeqArray
{

// the mode of R data allowing sparse matrix, defined in >= gdsfmt_1.23.6
#ifndef GDS_R_READ_ALLOW_SP_MATRIX
#   define GDS_R_READ_ALLOW_SP_MATRIX    0
#endif

// check macro
#define CHECK_SAMPLE_DIMENSION    \
	if ((vm.NDim != 1) || (vm.Dim[0] != File.SampleNum()))    \
		throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
#define CHECK_VARIANT_ONE_DIMENSION    \
	if ((vm.NDim != 1) || (vm.Dim[0] != File.VariantNum()))    \
		throw ErrSeqArray(ERR_DIM, vm.Name.c_str());


// error information
static const char *ERR_DIM = "Invalid dimension of '%s'.";

// variable list
static const string VAR_SAMP_ID("sample.id");
static const string VAR_POSITION("position");
static const string VAR_CHROM("chromosome");
static const string VAR_ID("variant.id");
static const string VAR_ALLELE("allele");
static const string VAR_ANNOT_ID("annotation/id");
static const string VAR_ANNOT_QUAL("annotation/qual");
static const string VAR_ANNOT_FILTER("annotation/filter");
static const string VAR_GENOTYPE("genotype");
static const string VAR_GENO_INDEX("@genotype");
static const string VAR_PHASE("phase");

// variable list: internally generated
static const string VAR_CHROM_RLE("$chromosome");
static const string VAR_DOSAGE("$dosage");
static const string VAR_DOSAGE_ALT("$dosage_alt");
static const string VAR_DOSAGE_ALT2("$dosage_alt2");
static const string VAR_DOSAGE_SP("$dosage_sp");
static const string VAR_DOSAGE_SP2("$dosage_sp2");
static const string VAR_NUM_ALLELE("$num_allele");
static const string VAR_REF_ALLELE("$ref");
static const string VAR_ALT_ALLELE("$alt");
static const string VAR_CHROM_POS("$chrom_pos");
static const string VAR_CHROM_POS2("$chrom_pos2");
static const string VAR_CHROM_POS_ALLELE("$chrom_pos_allele");
static const string VAR_SAMPLE_INDEX("$sample_index");
static const string VAR_VARIANT_INDEX("$variant_index");


/// the parameter structure in TVarMap::TFunction
struct COREARRAY_DLL_LOCAL TParam
{
	int use_raw;
	int padNA;
	int tolist;
	SEXP Env;
	/// constructor
	TParam(int _useraw, int _padNA, int _tolist, SEXP _Env)
	{
		use_raw = _useraw;
		padNA = _padNA;
		tolist = _tolist;
		Env = _Env;
	}
};


// ===========================================================
// Get data from a working space
// ===========================================================

/// get sample id from 'sample.id'
static SEXP get_sample_1d(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	C_BOOL *ss = File.Selection().pSample();
	return GDS_R_Array_Read(Var.Obj, NULL, NULL, &ss,
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0));
}

/// read the positions of selected variants (return an unprotected R object)
static SEXP read_position(CFileInfo &File)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = NEW_INTEGER(n);
	if (n > 0)
	{
		// read via the positions cached in a sliding window, instead of
		//     loading the positions of all variants into memory
		TSelection &Sel = File.Selection();
		File.PositionCache().Read(Sel.varStart, Sel.varEnd - Sel.varStart,
			Sel.pVariant() + Sel.varStart, INTEGER(rv_ans));
	}
	return rv_ans;
}

/// get position from 'position'
static SEXP get_position(CFileInfo &File, TVarMap &Var, void *param)
{
	return read_position(File);
}

/// get chromosome from 'chromosome'
static SEXP get_chrom(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		SEXP lastR = Rf_mkChar("");
		string lastS;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const string &ss = Chrom[i];
				if (ss != lastS)
				{
					lastS = ss;
					lastR = Rf_mkChar(ss.c_str());
				}
				SET_STRING_ELT(rv_ans, p++, lastR);
				n--;
			}
		}
	}
	UNPROTECT(1);
	return rv_ans;
}


// RLE-coded chromosome: a tuple of values and lengths in Python (an
//     S4Vectors::Rle object in R)

/// create a tuple of (values, lengths)
inline static SEXP new_s4vectors_rle(const vector<string> &val,
	const vector<int> &len)
{
	const int n = val.size();
	// parameter: values
	SEXP var_val = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		for (int i=0; i < n; i++)
		{
			const string &s = val[i];
			SET_STRING_ELT(var_val, i, Rf_mkCharLen(s.c_str(), s.size()));
		}
	}
	// parameter: lengths
	SEXP var_len = PROTECT(NEW_INTEGER(n));
	if (n > 0)
		memcpy(INTEGER(var_len), &len[0], sizeof(int)*n);
	// output
	return SEXP::steal(PyTuple_Pack(2, var_val.get(), var_len.get()));
}

/// get RLE-coded chromosome from '$chromosome'
static SEXP get_chrom_rle(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	vector<int> rle_len;
	vector<string> rle_val;
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t i = Sel.varStart;
		string lastS;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const string &ss = Chrom[i];
				if ((ss != lastS) || rle_len.empty())
				{
					rle_len.push_back(1);
					rle_val.push_back(ss);
					lastS = ss;
				} else {
					rle_len.back()++;
				}
				n--;
			}
		}
	}
	// return (values, lengths)
	return new_s4vectors_rle(rle_val, rle_len);
}

/// get variant-specific data from node without indexing (e.g., variant.id)
static SEXP get_data_1d(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	TSelection &Sel = File.Selection();
	Sel.GetStructVariant();
	C_BOOL *ss = Sel.pVariant() + Sel.varStart;
	C_Int32 dimst  = Sel.varStart;
	C_Int32 dimcnt = Sel.varEnd - Sel.varStart;
	return GDS_R_Array_Read(Var.Obj, &dimst, &dimcnt, &ss,
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0));
}

/// get if I32 is needed for genotypes or not
inline static bool get_geno_is_i32(const TParam *P, CApply_Variant_Geno &NodeVar)
{
	if  (P->use_raw == 0)
		return true;
	else if (P->use_raw == NA_INTEGER)
		return NodeVar.NeedIntType();
	else
		return false;
}

/// get genotypes from 'genotype/data'
static SEXP get_genotype(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Geno NodeVar(File, P->use_raw);
		// size to be allocated
		ssize_t SIZE = (ssize_t)nSample * File.Ploidy();
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(NEW_RAW(nVariant * SIZE));
			C_UInt8 *base = (C_UInt8 *)RAW(rv_ans);
			do {
				NodeVar.ReadGenoData(base);
				base += SIZE;
			} while (NodeVar.Next());
		} else {
			rv_ans = PROTECT(NEW_INTEGER(nVariant * SIZE));
			int *base = INTEGER(rv_ans);
			do {
				NodeVar.ReadGenoData(base);
				base += SIZE;
			} while (NodeVar.Next());
		}
		// return R object
		SEXP dim = PROTECT(NEW_INTEGER(3));
		int *p = INTEGER(dim);
		p[0] = File.Ploidy(); p[1] = nSample; p[2] = nVariant;
		SET_DIM(rv_ans, dim);
		SET_DIMNAMES(rv_ans, R_Geno_Dim3_Name);
		UNPROTECT(2);
	} else {
		// an empty array in Python (NULL in R)
		rv_ans = Rf_alloc3DArray(RAWSXP, File.Ploidy(), nSample, nVariant);
	}
	// output
	return rv_ans;
}

/// get phasing status from 'phase/data', TODO: optimize
static SEXP get_phase(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	TSelection &Sel = File.Selection();
	C_BOOL *ss[3] = { Sel.pVariant(), Sel.pSample(), NULL };
	if (Var.NDim == 3)
		ss[2] = NeedArrayTRUEs(Var.Dim[2]);
	return GDS_R_Array_Read(Var.Obj, NULL, NULL, ss,
		GDS_R_READ_DEFAULT_MODE | GDS_R_READ_ALLOW_SP_MATRIX |
		(P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0));
}

/// get dosage of reference allele from 'genotype/data'
static SEXP get_dosage(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, false, false);
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(Rf_allocMatrix(RAWSXP, nSample, nVariant));
			C_UInt8 *base = (C_UInt8 *)RAW(rv_ans);
			do {
				NodeVar.ReadDosage(base);
				base += nSample;
			} while (NodeVar.Next());
		} else {
			rv_ans = PROTECT(Rf_allocMatrix(INTSXP, nSample, nVariant));
			int *base = INTEGER(rv_ans);
			do {
				NodeVar.ReadDosage(base);
				base += nSample;
			} while (NodeVar.Next());
		}
		SET_DIMNAMES(rv_ans, R_Dosage_Name);
		UNPROTECT(1);
	} else {
		// an empty array in Python (NULL in R)
		rv_ans = Rf_allocMatrix(RAWSXP, nSample, nVariant);
	}
	// output
	return rv_ans;
}

/// get dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_alt(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, true, false);
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(Rf_allocMatrix(RAWSXP, nSample, nVariant));
			C_UInt8 *base = (C_UInt8 *)RAW(rv_ans);
			do {
				NodeVar.ReadDosageAlt(base);
				base += nSample;
			} while (NodeVar.Next());
		} else {
			rv_ans = PROTECT(Rf_allocMatrix(INTSXP, nSample, nVariant));
			int *base = INTEGER(rv_ans);
			do {
				NodeVar.ReadDosageAlt(base);
				base += nSample;
			} while (NodeVar.Next());
		}
		SET_DIMNAMES(rv_ans, R_Dosage_Name);
		UNPROTECT(1);
	} else {
		// an empty array in Python (NULL in R)
		rv_ans = Rf_allocMatrix(RAWSXP, nSample, nVariant);
	}
	// output
	return rv_ans;
}

/// get dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_alt2(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, true, true);
		if (!get_geno_is_i32(P, NodeVar))
		{
			rv_ans = PROTECT(Rf_allocMatrix(RAWSXP, nSample, nVariant));
			C_UInt8 *base = (C_UInt8 *)RAW(rv_ans);
			do {
				NodeVar.ReadDosageAlt_p(base);
				base += nSample;
			} while (NodeVar.Next());
		} else {
			rv_ans = PROTECT(Rf_allocMatrix(INTSXP, nSample, nVariant));
			int *base = INTEGER(rv_ans);
			do {
				NodeVar.ReadDosageAlt_p(base);
				base += nSample;
			} while (NodeVar.Next());
		}
		SET_DIMNAMES(rv_ans, R_Dosage_Name);
		UNPROTECT(1);
	} else {
		// an empty array in Python (NULL in R)
		rv_ans = Rf_allocMatrix(RAWSXP, nSample, nVariant);
	}
	// output
	return rv_ans;
}

inline static void check_vector_size(size_t n)
{
#ifdef COREARRAY_REGISTER_BIT64
	if (n > 2147483647)
		throw ErrSeqArray("There are too many non-zeros in a sparse matrix.");
#endif
}

/// get sparse form of dosage of alternative allele(s) from 'genotype/data'
static SEXP get_dosage_sp(CFileInfo &File, TVarMap &Var, void *param)
{
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, true, false);
		const bool isI32 = NodeVar.NeedIntType();
		// dgCMatrix@x, @i, @p
		SEXP x_r, i_r;
		SEXP p_r = PROTECT(NEW_INTEGER(nVariant+1));
		int *p = INTEGER(p_r), i_col;
		p[0] = i_col = 0;
		// use RAW or integer
		if (!isI32 && nSample<16777216)  // 2^24
		{
			SEXP buffer = PROTECT(NEW_RAW(nSample));
			C_UInt8 *g_buf = (C_UInt8*)RAW(buffer);
			// dgCMatrix@i & @x (i << 8 | x)
			vector<C_UInt32> i_x;
			i_x.reserve(nSample);
			do {
				NodeVar.ReadDosageAlt(g_buf);
				// get # of nonzero
				size_t nnzero = vec_i8_count((char *)g_buf, nSample, 0);
				i_x.reserve(i_x.size() + nnzero);
				// fill i & x
				for (ssize_t j=0; j < nSample; j++)
				{
					C_UInt8 g = g_buf[j];
					if (g != 0)
						i_x.push_back((C_UInt32(j) << 8) | g);
				}
				// update p
				p[++i_col] = i_x.size();
			} while (NodeVar.Next());
			UNPROTECT(1);  // free buffer
			const size_t n = i_x.size();
			check_vector_size(n);
			// dgCMatrix@x & @i
			x_r = PROTECT(NEW_NUMERIC(n));
			i_r = PROTECT(NEW_INTEGER(n));
			double *x_r_p = REAL(x_r);
			int *i_r_p = INTEGER(i_r);
			for (size_t i=0; i < n; i++)
			{
				C_UInt32 v = i_x[i];
				C_UInt8 g = v;
				x_r_p[i] = (g != NA_RAW) ? g : NA_REAL;
				i_r_p[i] = v >> 8;
			}
		} else {
			SEXP buffer = PROTECT(NEW_INTEGER(nSample));
			int *g_buf = INTEGER(buffer);
			// dgCMatrix@i & @x (i << 32 | x)
			vector<C_UInt64> i_x;
			i_x.reserve(nSample);
			do {
				NodeVar.ReadDosageAlt(g_buf);
				// get # of nonzero
				size_t nnzero = vec_i32_count(g_buf, nSample, 0);
				i_x.reserve(i_x.size() + nnzero);
				// fill i & x
				for (ssize_t j=0; j < nSample; j++)
				{
					int g = g_buf[j];
					if (g != 0)
						i_x.push_back((C_UInt64(j) << 32) | C_UInt32(g));
				}
				// update p
				p[++i_col] = i_x.size();
			} while (NodeVar.Next());
			UNPROTECT(1);  // free buffer
			const size_t n = i_x.size();
			check_vector_size(n);
			// dgCMatrix@x & @i
			x_r = PROTECT(NEW_NUMERIC(n));
			i_r = PROTECT(NEW_INTEGER(n));
			double *x_r_p = REAL(x_r);
			int *i_r_p = INTEGER(i_r);
			for (size_t i=0; i < n; i++)
			{
				C_UInt64 v = i_x[i];
				int g = v;
				x_r_p[i] = (g != NA_INTEGER) ? g : NA_REAL;
				i_r_p[i] = v >> 32;
			}
		}
		// new dgCMatrix
		rv_ans = GDS_New_SpCMatrix2(x_r, i_r, p_r, nSample, nVariant);
		UNPROTECT(3);
	} else {
		// an empty matrix in Python (NULL in R)
		SEXP p_r = NEW_INTEGER(nVariant+1);
		memset(INTEGER(p_r), 0, sizeof(int)*(nVariant+1));
		rv_ans = GDS_New_SpCMatrix2(NEW_NUMERIC(0), NEW_INTEGER(0), p_r,
			nSample, nVariant);
	}
	// output
	return rv_ans;
}

/// get sparse form of dosage of alternative allele(s), allow partial missing
static SEXP get_dosage_sp2(CFileInfo &File, TVarMap &Var, void *param)
{
	SEXP rv_ans = R_NilValue;
	const ssize_t nSample  = File.SampleSelNum();
	const ssize_t nVariant = File.VariantSelNum();
	if ((nSample > 0) && (nVariant > 0))
	{
		// initialize GDS genotype Node
		CApply_Variant_Dosage NodeVar(File, false, true, true);
		const bool isI32 = NodeVar.NeedIntType();
		// dgCMatrix@x, @i, @p
		SEXP x_r, i_r;
		SEXP p_r = PROTECT(NEW_INTEGER(nVariant+1));
		int *p = INTEGER(p_r), i_col;
		p[0] = i_col = 0;
		// use RAW or integer
		if (!isI32 && nSample<16777216)  // 2^24
		{
			SEXP buffer = PROTECT(NEW_RAW(nSample));
			C_UInt8 *g_buf = (C_UInt8*)RAW(buffer);
			// dgCMatrix@i & @x (i << 8 | x)
			vector<C_UInt32> i_x;
			i_x.reserve(nSample);
			do {
				NodeVar.ReadDosageAlt_p(g_buf);
				// get # of nonzero
				size_t nnzero = vec_i8_count((char *)g_buf, nSample, 0);
				i_x.reserve(i_x.size() + nnzero);
				// fill i & x
				for (ssize_t j=0; j < nSample; j++)
				{
					C_UInt8 g = g_buf[j];
					if (g != 0)
						i_x.push_back((C_UInt32(j) << 8) | g);
				}
				// update p
				p[++i_col] = i_x.size();
			} while (NodeVar.Next());
			UNPROTECT(1);  // free buffer
			const size_t n = i_x.size();
			check_vector_size(n);
			// dgCMatrix@x & @i
			x_r = PROTECT(NEW_NUMERIC(n));
			i_r = PROTECT(NEW_INTEGER(n));
			double *x_r_p = REAL(x_r);
			int *i_r_p = INTEGER(i_r);
			for (size_t i=0; i < n; i++)
			{
				C_UInt32 v = i_x[i];
				C_UInt8 g = v;
				x_r_p[i] = (g != NA_RAW) ? g : NA_REAL;
				i_r_p[i] = v >> 8;
			}
		} else {
			SEXP buffer = PROTECT(NEW_INTEGER(nSample));
			int *g_buf = INTEGER(buffer);
			// dgCMatrix@i & @x (i << 32 | x)
			vector<C_UInt64> i_x;
			i_x.reserve(nSample);
			do {
				NodeVar.ReadDosageAlt_p(g_buf);
				// get # of nonzero
				size_t nnzero = vec_i32_count(g_buf, nSample, 0);
				i_x.reserve(i_x.size() + nnzero);
				// fill i & x
				for (ssize_t j=0; j < nSample; j++)
				{
					int g = g_buf[j];
					if (g != 0)
						i_x.push_back((C_UInt64(j) << 32) | C_UInt32(g));
				}
				// update p
				p[++i_col] = i_x.size();
			} while (NodeVar.Next());
			UNPROTECT(1);  // free buffer
			const size_t n = i_x.size();
			check_vector_size(n);
			// dgCMatrix@x & @i
			x_r = PROTECT(NEW_NUMERIC(n));
			i_r = PROTECT(NEW_INTEGER(n));
			double *x_r_p = REAL(x_r);
			int *i_r_p = INTEGER(i_r);
			for (size_t i=0; i < n; i++)
			{
				C_UInt64 v = i_x[i];
				int g = v;
				x_r_p[i] = (g != NA_INTEGER) ? g : NA_REAL;
				i_r_p[i] = v >> 32;
			}
		}
		// new dgCMatrix
		rv_ans = GDS_New_SpCMatrix2(x_r, i_r, p_r, nSample, nVariant);
		UNPROTECT(3);
	} else {
		// an empty matrix in Python (NULL in R)
		SEXP p_r = NEW_INTEGER(nVariant+1);
		memset(INTEGER(p_r), 0, sizeof(int)*(nVariant+1));
		rv_ans = GDS_New_SpCMatrix2(NEW_NUMERIC(0), NEW_INTEGER(0), p_r,
			nSample, nVariant);
	}
	// output
	return rv_ans;
}

/// get the number of alleles for each variant
static SEXP get_num_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_INTEGER(num));
	CVectorRead<string> D(Var.Obj, Sel.pVariant(), Sel.varStart, num);
	vector<string> buffer(1024);
	int n, *p = INTEGER(rv_ans);
	while ((n = D.Read(&buffer[0], 1024)) > 0)
	{
		for (int i=0; i < n; i++)
			*p++ = GetNumOfAllele(buffer[i].c_str());
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the reference allele for each variant
static SEXP get_ref_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(num));
	CVectorRead<string> D(Var.Obj, Sel.pVariant(), Sel.varStart, num);
	vector<string> buffer(1024);
	int n, k = 0;
	while ((n = D.Read(&buffer[0], 1024)) > 0)
	{
		for (int i=0; i < n; i++)
		{
			const char *p = buffer[i].c_str();
			size_t m = 0;
			for (const char *s=p; *s!=',' && *s!=0; s++) m++;
			SET_STRING_ELT(rv_ans, k++, Rf_mkCharLen(p, m));
		}
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the alternative allele for each variant
static SEXP get_alt_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(num));
	CVectorRead<string> D(Var.Obj, Sel.pVariant(), Sel.varStart, num);
	vector<string> buffer(1024);
	int n, k = 0;
	while ((n = D.Read(&buffer[0], 1024)) > 0)
	{
		for (int i=0; i < n; i++)
		{
			const char *p = buffer[i].c_str();
			for (; *p!=',' && *p!=0;) p++;
			if (*p == ',') p++;
			SET_STRING_ELT(rv_ans, k++, Rf_mkChar(p));
		}
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the combination of chromosome and position ($chrom_pos)
static SEXP get_chrom_pos(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		SEXP Pos = PROTECT(read_position(File));  // selected positions
		const int *pos = INTEGER(Pos);
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		char buf[1024] = { 0 };
		for (; n > 0; i++)
		{
			if (*s++)
			{
				snprintf(buf, sizeof(buf), "%s:%d", Chrom[i].c_str(), pos[p]);
				SET_STRING_ELT(rv_ans, p++, Rf_mkChar(buf));
				n--;
			}
		}
		UNPROTECT(1);
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the combination of chromosome and position ($chrom_pos2)
static SEXP get_chrom_pos2(CFileInfo &File, TVarMap &Var, void *param)
{
	int n = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(n));
	if (n > 0)
	{
		CChromIndex &Chrom = File.Chromosome();
		TSelection &Sel = File.Selection();
		SEXP Pos = PROTECT(read_position(File));  // selected positions
		const int *pos = INTEGER(Pos);
		C_BOOL *s = Sel.pVariant() + Sel.varStart;
		size_t p = 0, i = Sel.varStart;
		char buf1[1024] = { 0 };
		char buf2[1024] = { 0 };
		char *p1 = buf1, *p2 = buf2;
		int dup = 0;
		for (; n > 0; i++)
		{
			if (*s++)
			{
				const char *chr = Chrom[i].c_str();
				snprintf(p1, sizeof(buf1), "%s:%d", chr, pos[p]);
				if (strcmp(p1, p2) == 0)
				{
					dup ++;
					snprintf(p1, sizeof(buf1), "%s:%d_%d", chr, pos[p], dup);
					SET_STRING_ELT(rv_ans, p++, Rf_mkChar(p1));
				} else {
					char *tmp;
					tmp = p1; p1 = p2; p2 = tmp;
					SET_STRING_ELT(rv_ans, p++, Rf_mkChar(p2));
					dup = 0;
				}
				n--;
			}
		}
		UNPROTECT(1);
	}
	UNPROTECT(1);
	return rv_ans;
}

/// get the combination of chromosome, position and allele ($chrom_pos_allele)
static SEXP get_chrom_pos_allele(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	CChromIndex &Chrom = File.Chromosome();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = PROTECT(NEW_CHARACTER(num));
	SEXP Pos = PROTECT(read_position(File));  // selected positions
	const int *PosSel = INTEGER(Pos);
	C_BOOL *sel = Sel.pVariant();
	CVectorRead<string> D(Var.Obj, sel, Sel.varStart, num);
	C_BOOL *psel = sel + Sel.varStart;
	vector<string> buffer(1024);
	char strbuf[8192] = { 0 };
	int n, k = 0;
	while ((n = D.Read(&buffer[0], 1024)) > 0)
	{
		for (int i=0; i < n; i++)
		{
			while (!*psel) psel++;
			size_t j = (psel++) - sel;
			const int pos = PosSel[k];
			const char *chr = Chrom[j].c_str();
			const char *allele = buffer[i].c_str();
			for (char *p=(char*)allele; *p; p++)
				if (*p == ',') *p = '_';
			snprintf(strbuf, sizeof(strbuf), "%s:%d_%s", chr, pos, allele);
			SET_STRING_ELT(rv_ans, k++, Rf_mkChar(strbuf));
		}
	}
	UNPROTECT(2);
	return rv_ans;
}

/// get the indices of selected samples ($sample_index)
static SEXP get_sample_index(CFileInfo &File, TVarMap &Var, void *param)
{
	ssize_t num = File.SampleSelNum();
	SEXP rv_ans = NEW_INTEGER(num);
	int *p = INTEGER(rv_ans), i = 0;
	const C_BOOL *s = File.Selection().pSample();
	while (num > 0)
		if (s[i++]) { *p++ = i-1; num--; }  // starting from 0 in Python
	return rv_ans;
}

/// get the indices of selected variants ($variant_index)
static SEXP get_variant_index(CFileInfo &File, TVarMap &Var, void *param)
{
	TSelection &Sel = File.Selection();
	ssize_t num = File.VariantSelNum();
	SEXP rv_ans = NEW_INTEGER(num);
	int *p = INTEGER(rv_ans), i = Sel.varStart;
	const C_BOOL *s = Sel.pVariant();
	while (num > 0)
		if (s[i++]) { *p++ = i-1; num--; }  // starting from 0 in Python
	return rv_ans;
}

// ===========================================================
// Variable-length data: annotation/info and annotation/format
// ===========================================================

/// convert variable-length data to a list of arrays, the i-th array is a
///     copy of val[k:(k+len[i])] along the first dimension (any data type)
static SEXP get_list(SEXP len, SEXP val)
{
	const int n = Rf_length(len);
	SEXP rv_ans = PROTECT(NEW_LIST(n));
	const int *psel = INTEGER(len);
	Py_ssize_t pt = 0;
	for (int i=0; i < n; i++)
	{
		SEXP v = SEXP::steal(PySequence_GetSlice(val.get(), pt, pt + psel[i]));
		SET_ELEMENT(rv_ans, i,
			SEXP::steal(PyArray_NewCopy(PYARRAY(v), NPY_CORDER)));
		pt += psel[i];
	}
	UNPROTECT(1);
	return rv_ans;
}

/// an array with the length of 'len' from 'val' (one-dimensional, at most
///     one value for each variant), a missing value is filled if len[i] is 0:
///     NaN for a floating-point number, None for a str object, False for
///     bool, the minimum value for a signed integer (e.g., INT_MIN for int32
///     as a missing value stored in a GDS file), the maximum value for an
///     unsigned integer and 0xFF for a byte
static SEXP get_pad_na(SEXP len, SEXP val)
{
	PyArrayObject *src = PYARRAY(val);
	const int *psel = INTEGER(len);
	const npy_intp n = Rf_length(len);
	SEXP rv_ans = PROTECT(PyArray_NewLike(val, 1, &n));
	PyArrayObject *dst = PYARRAY(rv_ans);
	const size_t sz = PyArray_ITEMSIZE(src);
	const char kind = PyArray_DESCR(src)->kind;

	if (kind == 'O')
	{
		PyObject **p = (PyObject**)PyArray_DATA(dst);
		PyObject **s = (PyObject**)PyArray_DATA(src);
		for (npy_intp i=0; i < n; i++)
		{
			PyObject *v = psel[i] ? (*s++) : Py_None;
			if (!v) v = Py_None;
			Py_INCREF(v);
			PyObject *old = p[i];
			p[i] = v;
			Py_XDECREF(old);
		}
	} else {
		// the missing value
		char na[16];
		if (sz > sizeof(na))
			throw ErrSeqArray("Not support data type for pad_na=True.");
		if (kind == 'f')
		{
			if (sz == sizeof(double))
			{
				const double v = R_NaN; memcpy(na, &v, sz);
			} else if (sz == sizeof(float))
			{
				const float v = (float)R_NaN; memcpy(na, &v, sz);
			} else
				throw ErrSeqArray("Not support data type for pad_na=True.");
		} else if (kind == 'b')
		{
			memset(na, 0, sz);
		} else if (kind == 'u' || (kind == 'i' && sz == 1))
		{
			memset(na, 0xFF, sz);
		} else if (kind == 'i')
		{
			switch (sz)
			{
			case 2:
				{ const C_Int16 v = (C_Int16)0x8000; memcpy(na, &v, sz); break; }
			case 4:
				{ const C_Int32 v = (C_Int32)0x80000000; memcpy(na, &v, sz); break; }
			case 8:
				{
					const C_Int64 v = (C_Int64)(C_UInt64(1) << 63);
					memcpy(na, &v, sz); break;
				}
			default:
				throw ErrSeqArray("Not support data type for pad_na=True.");
			}
		} else
			throw ErrSeqArray("Not support data type for pad_na=True.");

		char *p = PyArray_BYTES(dst);
		const char *s = PyArray_BYTES(src);
		for (npy_intp i=0; i < n; i++, p+=sz)
		{
			if (psel[i])
			{
				memcpy(p, s, sz); s += sz;
			} else
				memcpy(p, na, sz);
		}
	}

	UNPROTECT(1);
	return rv_ans;
}

/// get data from annotation/info/VARIABLE
static SEXP get_info(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	const C_UInt32 UseMode =
		GDS_R_READ_DEFAULT_MODE | (P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0);

	SEXP rv_ans = R_NilValue;
	TSelection &Sel = File.Selection();
	CIndex &V = Var.Index;
	if (!V.HasIndex() || (P->padNA==TRUE && V.IsFixedOne()))
	{
		// no index or fixed-one
		Sel.GetStructVariant();
		C_BOOL *ss[2] = { Sel.pVariant()+Sel.varStart, NULL };
		if (Var.NDim == 2)
			ss[1] = NeedArrayTRUEs(Var.Dim[1]);
		C_Int32 dimst[2]  = { C_Int32(Sel.varStart), 0 };
		C_Int32 dimcnt[2] = { C_Int32(Sel.varEnd-Sel.varStart), Var.Dim[1] };
		rv_ans = GDS_R_Array_Read(Var.Obj, dimst, dimcnt, ss, UseMode);
		if (Var.IsBit1)
		{
			PROTECT(rv_ans);
			rv_ans = AS_LOGICAL(rv_ans);
			UNPROTECT(1);
		}
	} else {
		// with index
		int var_start, var_count;
		vector<C_BOOL> var_sel;
		// get var_start, var_count, var_sel
		SEXP I32 = PROTECT(V.GetLen_Sel(Sel.pVariant(), var_start, var_count,
			var_sel));

		C_BOOL *ss[2] = { &var_sel[0], NULL };
		C_Int32 dimst[2]  = { var_start, 0 };
		C_Int32 dimcnt[2] = { var_count, 0 };
		if (Var.NDim == 2)
		{
			GDS_Array_GetDim(Var.Obj, dimcnt, 2);
			dimcnt[0] = var_count;
		}
		SEXP val = PROTECT(GDS_R_Array_Read(Var.Obj, dimst, dimcnt, ss, UseMode));
		if (Var.IsBit1)
		{
			UNPROTECT(1);
			val = AS_LOGICAL(val);
			PROTECT(val);
		}

		if (P->padNA==TRUE && V.ValLenMax()==1 && Var.NDim==1)
		{
			// can be flatten
			rv_ans = get_pad_na(I32, val);
		} else if (P->tolist)
		{
			// convert to a list of arrays
			rv_ans = get_list(I32, val);
		} else {
			// create VarData(length, data)
			rv_ans = PyNewVarData(I32, val);
		}
		UNPROTECT(2);
	}
	// output
	return rv_ans;
}

/// get data from annotation/format/VARIABLE
static SEXP get_format(CFileInfo &File, TVarMap &Var, void *param)
{
	const TParam *P = (const TParam*)param;
	const C_UInt32 UseMode =
		GDS_R_READ_DEFAULT_MODE | GDS_R_READ_ALLOW_SP_MATRIX |
		(P->use_raw ? GDS_R_READ_ALLOW_RAW_TYPE : 0);

	SEXP rv_ans = R_NilValue;
	TSelection &Sel = File.Selection();
	Sel.GetStructVariant();
	CIndex &V = Var.Index;
	if (!V.HasIndex() || (P->padNA==TRUE && V.IsFixedOne()))
	{
		// no index or fixed-one
		Sel.GetStructVariant();
		C_BOOL *ss[2] = { Sel.pVariant()+Sel.varStart, Sel.pSample() };
		C_Int32 dimst[2]  = { C_Int32(Sel.varStart), 0 };
		C_Int32 dimcnt[2] = { C_Int32(Sel.varEnd-Sel.varStart), Var.Dim[1] };
		rv_ans = GDS_R_Array_Read(Var.Obj, dimst, dimcnt, ss, UseMode);

	} else {
		int var_start, var_count;
		vector<C_BOOL> var_sel;
		SEXP I32 = PROTECT(V.GetLen_Sel(Sel.pVariant(), var_start, var_count,
			var_sel));

		C_BOOL *ss[2] = { &var_sel[0], Sel.pSample() };
		C_Int32 dimst[2]  = { var_start, 0 };
		C_Int32 dimcnt[2];
		GDS_Array_GetDim(Var.Obj, dimcnt, 2);
		dimcnt[0] = var_count;

		SEXP val = PROTECT(GDS_R_Array_Read(Var.Obj, dimst, dimcnt, ss, UseMode));
		if (!P->tolist)
		{
			// create VarData(length, data)
			rv_ans = PyNewVarData(I32, val);
		} else {
			// convert to a list of arrays
			rv_ans = get_list(I32, val);
		}
		UNPROTECT(2);
	}
	// output
	return rv_ans;
}

/// get TVarMap from a variable name
COREARRAY_DLL_LOCAL TVarMap &VarGetStruct(CFileInfo &File, const string &name)
{
	// find variable
	map<string, TVarMap> &VarMap = File.VarMap();
	map<string, TVarMap>::iterator it = VarMap.find(name);
	if (it == VarMap.end())
	{
		// if it is not initialized
		TVarMap vm;
		if (name == VAR_SAMP_ID)
		{
			vm.Init(File, name, get_sample_1d);
			CHECK_SAMPLE_DIMENSION
		} else if (name == VAR_POSITION)
		{
			vm.Init(File, name, get_position);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM)
		{
			vm.Init(File, name, get_chrom);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name==VAR_ID || name==VAR_ALLELE || name==VAR_ANNOT_ID ||
			name==VAR_ANNOT_QUAL || name==VAR_ANNOT_FILTER)
		{
			vm.Init(File, name, get_data_1d);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_GENOTYPE)
		{
			vm.Init(File, "genotype/data", get_genotype);
		} else if (name == VAR_GENO_INDEX)
		{
			vm.Init(File, "genotype/@data", get_data_1d);  // TODO
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_PHASE)
		{
			vm.Init(File, "phase/data", get_phase);
			if ((vm.NDim < 2) || (vm.NDim > 3) ||
					(vm.Dim[0] != File.VariantNum()) ||
					(vm.Dim[1] != File.SampleNum()))
				throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
		} else
		// ===========================================================
		// internally generated variables
		if (name == VAR_CHROM_RLE)
		{
			vm.Init(File, VAR_CHROM, get_chrom_rle);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_DOSAGE)
		{
			vm.Func = get_dosage;
		} else if (name == VAR_DOSAGE_ALT)
		{
			vm.Func = get_dosage_alt;
		} else if (name == VAR_DOSAGE_ALT2)
		{
			vm.Func = get_dosage_alt2;
		} else if (name == VAR_DOSAGE_SP)
		{
			vm.Func = get_dosage_sp;
		} else if (name == VAR_DOSAGE_SP2)
		{
			vm.Func = get_dosage_sp2;
		} else if (name == VAR_NUM_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_num_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_REF_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_ref_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_ALT_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_alt_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS)
		{
			vm.Init(File, VAR_CHROM, get_chrom_pos);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS2)
		{
			vm.Init(File, VAR_CHROM, get_chrom_pos2);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_CHROM_POS_ALLELE)
		{
			vm.Init(File, VAR_ALLELE, get_chrom_pos_allele);
			CHECK_VARIANT_ONE_DIMENSION
		} else if (name == VAR_SAMPLE_INDEX)
		{
			vm.Func = get_sample_index;
		} else if (name == VAR_VARIANT_INDEX)
		{
			vm.Func = get_variant_index;
		} else 
		// ===========================================================
		// annotation info
		if (strncmp(name.c_str(), "annotation/info/", 16) == 0)
		{
			if (name.find('@') == string::npos)
			{
				vm.InitWtIndex(File, name, get_info);
				if ((vm.NDim != 1) && (vm.NDim != 2))
					throw ErrSeqArray(ERR_DIM, name.c_str());
			} else {
				vm.Init(File, name, get_data_1d);  // TODO
				CHECK_VARIANT_ONE_DIMENSION
			}
		} else
		// ===========================================================
		// annotation format
		if (strncmp(name.c_str(), "annotation/format/@", 19) == 0)
		{
			string name2(name);
			name2.erase(18, 1).append("/@data");
			vm.Init(File, name2, get_data_1d);  // TODO
			CHECK_VARIANT_ONE_DIMENSION
		} else if (strncmp(name.c_str(), "annotation/format/", 18) == 0)
		{
			vm.InitWtIndex(File, name + "/data", get_format);
			if (vm.NDim != 2)
				throw ErrSeqArray(ERR_DIM, vm.Name.c_str());
		} else
		// ===========================================================
		// annotation sample
		if (strncmp(name.c_str(), "sample.annotation/", 18) == 0)
		{
			vm.Init(File, name, get_sample_1d);
			CHECK_SAMPLE_DIMENSION
		} else
		// ===========================================================
		// invalid variable name
		{
			throw ErrSeqArray(
				"'%s' is not a valid variable name. See help(get_data)",
				name.c_str());
		}

		VarMap[name] = vm;
		it = VarMap.find(name);
	}
	return it->second;
}


/// get data from a SeqArray GDS file
static SEXP VarGetData(CFileInfo &File, const string &name, int use_raw,
	int padNA, int tolist, SEXP Env)
{
	TVarMap &vm = VarGetStruct(File, name);
	if (vm.Obj)
	{
		PdGDSObj node;
		int node_id;
		if (GDS_Node_Load(vm.Obj, vm.ObjID, name.c_str(), File.File(),
			&node, &node_id))
		{
			vm.Obj = node;
			vm.ObjID = node_id;
		}
	}
	TParam param(use_raw, padNA, tolist, Env);
	return (*vm.Func)(File, vm, &param);
}

}


// =======================================================================

using namespace SeqArray;

/// Get data from a working space
///   var_name: a str, or a list of str (then a list is returned)
///   UseRaw: None (NA) for a byte array if possible
COREARRAY_DLL_LOCAL SEXP SEQ_GetData(SEXP gdsfile, SEXP var_name, SEXP UseRaw,
	SEXP PadNA, SEXP ToList)
{
	// var_name
	const bool single_var = PyUnicode_Check(var_name.get());
	if (!single_var && !Rf_isVectorList(var_name))
		Rf_error("'var_name' should be a str or a list of str.");
	// use_raw
	const int use_raw = Rf_asLogical(UseRaw);
	// pad_na
	const int padNA = Rf_asLogical(PadNA);
	if (padNA == NA_LOGICAL)
		Rf_error("'pad_na' must be True or False.");
	// to_list
	const int tolist = Rf_asLogical(ToList);
	if (tolist == NA_LOGICAL)
		Rf_error("'to_list' must be True or False.");

	COREARRAY_TRY
		// File information
		CFileInfo &File = GetFileInfo(gdsfile);
		// Get data
		if (single_var)
		{
			rv_ans = VarGetData(File, CHAR(var_name), use_raw, padNA, tolist,
				R_NilValue);
		} else {
			const int nlen = Rf_length(var_name);
			rv_ans = PROTECT(NEW_LIST(nlen));
			for (int i=0; i < nlen; i++)
			{
				SET_VECTOR_ELT(rv_ans, i,
					VarGetData(File, CHAR(STRING_ELT(var_name, i)), use_raw,
					padNA, tolist, R_NilValue));
			}
			UNPROTECT(1);
		}
	COREARRAY_CATCH
}

PY_EXPORT5(SEQ_GetData)


COREARRAY_DLL_LOCAL extern const char *Txt_Apply_VarIdx[];


/// Apply functions over variants in block
///   var_name: a str, or a list of str (then a dict is passed to FUN)
///   FUN: FUN([index,] x, ...), the index starts from 0
///   as_is: "none" or "list"
///   param: a dict of 'bsize', 'useraw' (None for auto), 'padNA', 'tolist'
///          and 'progress'
///   rho: a tuple of the additional arguments passed to FUN, or None
COREARRAY_DLL_LOCAL SEXP SEQ_BApply_Variant(SEXP gdsfile, SEXP var_name,
	SEXP FUN, SEXP as_is, SEXP var_index, SEXP param, SEXP rho)
{
	// bsize
	int bsize = Rf_asInteger(RGetListElement(param, "bsize"));
	if (bsize < 1)
		Rf_error("'bsize' must be >= 1.");
	// useraw: None (NA) for a byte array if possible
	int use_raw_flag = Rf_asLogical(RGetListElement(param, "useraw"));
	// padNA
	int padNA = Rf_asLogical(RGetListElement(param, "padNA"));
	if (padNA == NA_LOGICAL)
		Rf_error("'pad_na' must be True or False.");
	// tolist
	int tolist = Rf_asLogical(RGetListElement(param, "tolist"));
	if (tolist == NA_LOGICAL)
		Rf_error("'to_list' must be True or False.");
	// progress
	int prog_flag = Rf_asLogical(RGetListElement(param, "progress"));
	if (prog_flag == NA_LOGICAL)
		Rf_error("'progress' must be True or False.");

	if (!PyCallable_Check(FUN.get()))
		Rf_error("'fun' must be callable.");
	if (!Rf_isNull(rho) && !PyTuple_Check(rho.get()))
		Rf_error("the additional arguments must be a tuple.");

	// var_name: a str (the variable is passed to FUN), or a list (a dict)
	const bool single_var = PyUnicode_Check(var_name.get());
	if (!single_var && !Rf_isVectorList(var_name))
		Rf_error("'var_name' should be a str or a list of str.");

	COREARRAY_TRY

		// File information
		CFileInfo &File = GetFileInfo(gdsfile);
		File.VarMap().clear();

		// Selection
		TSelection &Selection = File.Selection();

		// as_is
		int DatType;
		{
			const char *s = CHAR(STRING_ELT(as_is, 0));
			if (strcmp(s, "list") == 0)
				DatType = 1;
			else if (strcmp(s, "none") == 0)
				DatType = 0;
			else
				throw ErrSeqArray("'as_is' is not valid!");
		}

		// the number of selected variants
		int nVariant = File.VariantSelNum();
		if (nVariant <= 0)
		{
			if (DatType == 1) rv_ans = NEW_LIST(0);
			return rv_ans;
		}

		// the number of data blocks
		int NumBlock = nVariant / bsize;
		if (nVariant % bsize) NumBlock ++;

		if (DatType == 1)
			rv_ans = NEW_LIST(NumBlock);

		// var_index
		int VarIdx = MatchText(CHAR(STRING_ELT(var_index, 0)), Txt_Apply_VarIdx);
		if (VarIdx < 0)
			throw ErrSeqArray("'var_index' is not valid!");

		// the variable names
		const int num_var = single_var ? 1 : Rf_length(var_name);
		if (num_var <= 0)
			throw ErrSeqArray("No variable name.");
		vector<string> var_list(num_var);
		for (int i=0; i < num_var; i++)
			var_list[i] = CHAR(STRING_ELT(var_name, i));

		// the arguments of FUN: [index,] x, ...
		const Py_ssize_t n_extra =
			Rf_isNull(rho) ? 0 : PyTuple_GET_SIZE(rho.get());
		const Py_ssize_t i_x = (VarIdx > 0) ? 1 : 0;

		// local selection
		TSelection &Sel = File.Push_Selection(true, false);

		try {
			Sel.ClearStructVariant();
			memset(Sel.pVariant(), 0, File.VariantNum());

			// the base selection 'Selection' is packed in bit vectors after
			// being pushed to the stack, use Selection.NextSelVariant() to
			// access it
			const size_t nBase = File.VariantNum();
			size_t iSel = 0;

			// progress object
			CProgress progress(NumBlock, R_NilValue, prog_flag);

			// for-loop
			for (int idx=0; idx < NumBlock; idx++)
			{
				SEXP R_fcall = SEXP::steal(PyTuple_New(i_x + 1 + n_extra));

				// the index starting from 0
				switch (VarIdx)
				{
				case 1:  // relative
					PyTuple_SET_ITEM(R_fcall.get(), 0,
						Rf_ScalarInteger(idx*bsize).release());
					break;
				case 2:  // absolute
					iSel = Selection.NextSelVariant(iSel);
					PyTuple_SET_ITEM(R_fcall.get(), 0,
						Rf_ScalarInteger(int(iSel)).release());
					break;
				}

				// assign sub-selection
				{
					// clear selection
					Sel.ClearSelectVariant();
					// find the first TRUE
					iSel = Selection.NextSelVariant(iSel);
					Sel.varStart = iSel;
					// for-loop
					C_BOOL *pNewSel = Sel.pVariant();
					int bs = bsize;
					for (; bs > 0; bs--)
					{
						iSel = Selection.NextSelVariant(iSel);
						if (iSel < nBase)
						{
							pNewSel[iSel] = TRUE;
							iSel ++;
						} else
							break;
					}
					Sel.varTrueNum = bsize - bs;
					Sel.varEnd = iSel;
				}

				// load data
				SEXP R_call_param;
				if (single_var)
				{
					R_call_param = VarGetData(File, var_list[0], use_raw_flag,
						padNA, tolist, R_NilValue);
				} else {
					R_call_param = SEXP::steal(PyDict_New());
					for (int i=0; i < num_var; i++)
					{
						SEXP tmp = VarGetData(File, var_list[i], use_raw_flag,
							padNA, tolist, R_NilValue);
						if (PyDict_SetItemString(R_call_param.get(),
								var_list[i].c_str(), tmp.get()) < 0)
							throw ErrPython();
					}
				}
				PyTuple_SET_ITEM(R_fcall.get(), i_x, R_call_param.release());

				for (Py_ssize_t i=0; i < n_extra; i++)
				{
					PyObject *v = PyTuple_GET_ITEM(rho.get(), i);
					Py_INCREF(v);
					PyTuple_SET_ITEM(R_fcall.get(), i_x + 1 + i, v);
				}

				// call the Python function
				SEXP call_val = SEXP::steal(
					PyObject_CallObject(FUN.get(), R_fcall.get()));

				// store data
				if (DatType == 1)
					SET_ELEMENT(rv_ans, idx, call_val);

				progress.Forward();

				// Ctrl-C
				if (PyErr_CheckSignals() < 0)
					throw ErrPython();
			}
		}
		catch (...) {
			// restore the selection, e.g., an exception raised in FUN
			File.Pop_Selection();
			throw;
		}

		File.Pop_Selection();

	COREARRAY_CATCH
}

PY_EXPORT7(SEQ_BApply_Variant)
