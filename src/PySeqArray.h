// ===========================================================
//
// PySeqArray.h: the Python binding of the SeqArray C++ sources
//
// Copyright (C) 2017-2026    Xiuwen Zheng
//
// This file is part of PySeqArray.
//
// PySeqArray is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License Version 3 as
// published by the Free Software Foundation.
//
// PySeqArray is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with PySeqArray.
// If not, see <http://www.gnu.org/licenses/>.

// The C++ sources in this folder are ported from the SeqArray R package
// (see UPSTREAM.md). To keep them close to the R package, so that a fix in
// the R package can be merged by comparing the files, this header provides a
// small part of the R C API on top of Python and NumPy objects:
//
//   SEXP                  a reference-counted handle of a Python object,
//                         PROTECT() and UNPROTECT() do nothing
//   INTSXP, NEW_INTEGER   a NumPy array of int32
//   REALSXP, NEW_NUMERIC  a NumPy array of float64
//   RAWSXP, NEW_RAW       a NumPy array of int8 (a byte)
//   LGLSXP, NEW_LOGICAL   a NumPy array of bool (one byte, not an int as in R)
//   STRSXP, NEW_CHARACTER a NumPy array of Python str objects
//   VECSXP, NEW_LIST      a Python list
//   R_NilValue            None
//   Rf_error()            throw a C++ exception, PY_EXPORTn() converts it to
//                         a Python exception
//
// The dimension of an R array is reversed in NumPy: an R array is stored in
// column-major order and a NumPy array in row-major order, so that an R array
// of [ploidy, sample, variant] is a NumPy array of (variant, sample, ploidy)
// with the same memory layout, e.g., Rf_allocMatrix(, nrow, ncol) returns an
// array with the shape (ncol, nrow).
//
// Missing values: NA_INTEGER is -1 here (not INT_MIN as in R) and NA_RAW is
// 0xFF, i.e., -1 in an array of int8, so that a missing genotype or dosage is
// always -1 in Python. NOTE: an integer read from a GDS node is not compared
// with NA_INTEGER in the sources here; a missing value of int32 stored in a
// GDS file is still INT_MIN.

#ifndef _HEADER_PY_SEQARRAY_
#define _HEADER_PY_SEQARRAY_

#include <Python.h>

#include <cmath>
#include <cstdarg>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <exception>
#include <string>

#define PY_ARRAY_UNIQUE_SYMBOL pyseqarray_ARRAY_API
#ifndef PYSEQARRAY_IMPORT_ARRAY
#   define NO_IMPORT_ARRAY
#endif
#include <numpy/arrayobject.h>

// the GDS C interface of pycorearray, and ErrCoreArray
#include <PyGDS_CPP.h>


// ===========================================================
// Exceptions
// ===========================================================

/// a Python exception has been set, e.g., raised in a user-defined function
class ErrPython: public std::exception
{
public:
	virtual const char *what() const throw()
		{ return "Python exception"; }
};

/// throw an exception with a formatted message as Rf_error() in R
COREARRAY_DLL_LOCAL void Rf_error(const char *fmt, ...);
/// a Python warning (RuntimeWarning) as Rf_warning() in R
COREARRAY_DLL_LOCAL void Rf_warning(const char *fmt, ...);

/// output to sys.stdout and flush it, as Rprintf() in R
COREARRAY_DLL_LOCAL void Rprintf(const char *fmt, ...);


// the function body between COREARRAY_TRY and COREARRAY_CATCH returns
// 'rv_ans' as in R; a C++ exception is handled in PY_EXPORTn()
#undef COREARRAY_TRY
#define COREARRAY_TRY    \
	SEXP rv_ans = R_NilValue; \
	{

#undef COREARRAY_CATCH
#define COREARRAY_CATCH    \
	} \
	return rv_ans;


// ===========================================================
// SEXP: a reference-counted handle of a Python object
// ===========================================================

class SEXP
{
public:
	SEXP(): obj(NULL) { }
	SEXP(std::nullptr_t): obj(NULL) { }
	SEXP(const SEXP &x): obj(x.obj) { Py_XINCREF(obj); }
	~SEXP() { Py_XDECREF(obj); }

	SEXP &operator=(const SEXP &x)
	{
		PyObject *old = obj;
		Py_XINCREF(x.obj);
		obj = x.obj;
		Py_XDECREF(old);
		return *this;
	}

	/// own a new reference, throw ErrPython if it is NULL (an error is set)
	static SEXP steal(PyObject *o)
	{
		if (!o) throw ErrPython();
		SEXP rv; rv.obj = o;
		return rv;
	}
	/// from a borrowed reference
	static SEXP borrow(PyObject *o)
	{
		SEXP rv; rv.obj = o;
		Py_XINCREF(o);
		return rv;
	}
	/// None
	static SEXP none() { return borrow(Py_None); }

	/// the borrowed reference
	inline PyObject *get() const { return obj; }
	/// the new reference returned to Python
	inline PyObject *release() { PyObject *o = obj; obj = NULL; return o; }

	inline bool operator==(const SEXP &x) const { return obj == x.obj; }
	inline bool operator!=(const SEXP &x) const { return obj != x.obj; }
	inline bool operator!() const { return obj == NULL; }
	inline explicit operator bool() const { return obj != NULL; }

private:
	PyObject *obj;
};

#define R_NilValue    (SEXP::none())
#define NA_STRING     (SEXP::none())

inline static const SEXP &PROTECT(const SEXP &x) { return x; }
#define UNPROTECT(n)    ((void)(n))


// ===========================================================
// Data types and missing values
// ===========================================================

#ifndef TRUE
#   define TRUE     1
#endif
#ifndef FALSE
#   define FALSE    0
#endif

typedef Py_ssize_t       R_xlen_t;
typedef int              R_len_t;
typedef unsigned char    Rbyte;

enum SEXPTYPE
{
	NILSXP  = 0,   ///< None
	LGLSXP  = 10,  ///< an array of bool
	INTSXP  = 13,  ///< an array of int32
	REALSXP = 14,  ///< an array of float64
	STRSXP  = 16,  ///< an array of str objects, or a str
	VECSXP  = 19,  ///< a list or tuple
	RAWSXP  = 24,  ///< an array of int8 or uint8
	ANYSXP  = 18   ///< others
};

/// the missing value of int32 in Python (not INT_MIN as in R)
#define NA_INTEGER    (-1)
/// the missing value of a logical value (None)
#define NA_LOGICAL    NA_INTEGER
/// the missing value of a byte (-1 in an array of int8)
#define NA_RAW        0xFF
/// the missing value of float64
#define NA_REAL       (std::nan(""))
#define R_NaN         (std::nan(""))

#define R_FINITE(x)    std::isfinite(x)
#define ISNAN(x)       std::isnan(x)


// ===========================================================
// R objects
// ===========================================================

inline static bool Rf_isNull(const SEXP &x)
	{ return !x.get() || (x.get() == Py_None); }

inline static PyArrayObject *PYARRAY(const SEXP &x)
	{ return (PyArrayObject*)x.get(); }

inline static bool PyIsArray(const SEXP &x)
	{ return x.get() && PyArray_Check(x.get()); }

/// the type of object
COREARRAY_DLL_LOCAL SEXPTYPE TYPEOF(const SEXP &x);

inline static bool Rf_isInteger(const SEXP &x)
	{ return PyIsArray(x) && (TYPEOF(x) == INTSXP); }
inline static bool Rf_isReal(const SEXP &x)
	{ return PyIsArray(x) && (TYPEOF(x) == REALSXP); }
inline static bool Rf_isLogical(const SEXP &x)
	{ return PyIsArray(x) && (TYPEOF(x) == LGLSXP); }
inline static bool IS_RAW(const SEXP &x)
	{ return PyIsArray(x) && (TYPEOF(x) == RAWSXP); }
inline static bool Rf_isString(const SEXP &x)
	{ return TYPEOF(x) == STRSXP; }
inline static bool Rf_isNumeric(const SEXP &x)
	{ return Rf_isInteger(x) || Rf_isReal(x); }
inline static bool Rf_isVectorList(const SEXP &x)
	{ return TYPEOF(x) == VECSXP; }

/// the number of elements
COREARRAY_DLL_LOCAL R_xlen_t XLENGTH(const SEXP &x);
inline static int Rf_length(const SEXP &x) { return (int)XLENGTH(x); }
inline static R_xlen_t Rf_xlength(const SEXP &x) { return XLENGTH(x); }

/// new arrays (not initialized) and lists
COREARRAY_DLL_LOCAL SEXP Rf_allocVector(SEXPTYPE type, R_xlen_t n);
/// a matrix of [nrow, ncol] in R, i.e., the shape (ncol, nrow) in NumPy
COREARRAY_DLL_LOCAL SEXP Rf_allocMatrix(SEXPTYPE type, int nrow, int ncol);
/// an array of [nrow, ncol, nface] in R, i.e., (nface, ncol, nrow) in NumPy
COREARRAY_DLL_LOCAL SEXP Rf_alloc3DArray(SEXPTYPE type, int nrow, int ncol,
	int nface);

inline static SEXP NEW_INTEGER(R_xlen_t n) { return Rf_allocVector(INTSXP, n); }
inline static SEXP NEW_NUMERIC(R_xlen_t n) { return Rf_allocVector(REALSXP, n); }
inline static SEXP NEW_LOGICAL(R_xlen_t n) { return Rf_allocVector(LGLSXP, n); }
inline static SEXP NEW_RAW(R_xlen_t n) { return Rf_allocVector(RAWSXP, n); }
inline static SEXP NEW_CHARACTER(R_xlen_t n) { return Rf_allocVector(STRSXP, n); }
inline static SEXP NEW_LIST(R_xlen_t n) { return Rf_allocVector(VECSXP, n); }

/// a new array with the same data type as 'x' (any NumPy data type)
COREARRAY_DLL_LOCAL SEXP PyArray_NewLike(const SEXP &x, int ndim,
	const npy_intp dims[]);

/// set the dimension of an array in place, 'dim' is the dimension in R
COREARRAY_DLL_LOCAL void SET_DIM(const SEXP &x, const SEXP &dim);
/// the dimension in R (i.e., the reversed shape) as an array of int32, or
///     None if it is not an array or it has only one dimension
COREARRAY_DLL_LOCAL SEXP GET_DIM(const SEXP &x);

// no dimnames, names of a list and class attribute in Python
#define SET_DIMNAMES(x, v)
#define SET_NAMES(x, v)
#define SET_CLASS(x, v)

/// pointers to the data of an array
inline static int *INTEGER(const SEXP &x)
	{ return (int*)PyArray_DATA(PYARRAY(x)); }
inline static double *REAL(const SEXP &x)
	{ return (double*)PyArray_DATA(PYARRAY(x)); }
inline static Rbyte *RAW(const SEXP &x)
	{ return (Rbyte*)PyArray_DATA(PYARRAY(x)); }
/// one byte for each element (not an int as in R)
inline static C_BOOL *LOGICAL(const SEXP &x)
	{ return (C_BOOL*)PyArray_DATA(PYARRAY(x)); }

/// a str object
COREARRAY_DLL_LOCAL SEXP Rf_mkCharLen(const char *s, size_t len);
inline static SEXP Rf_mkChar(const char *s) { return Rf_mkCharLen(s, strlen(s)); }
/// an array with a str object
COREARRAY_DLL_LOCAL SEXP Rf_mkString(const char *s);
/// the element of an array of str objects, a list of str or a str (i=0)
COREARRAY_DLL_LOCAL SEXP STRING_ELT(const SEXP &x, R_xlen_t i);
COREARRAY_DLL_LOCAL void SET_STRING_ELT(const SEXP &x, R_xlen_t i, const SEXP &v);
/// UTF-8 text of a str object, valid while the str object is alive
COREARRAY_DLL_LOCAL const char *CHAR(const SEXP &x);

/// the element of a list or tuple
COREARRAY_DLL_LOCAL SEXP VECTOR_ELT(const SEXP &x, R_xlen_t i);
COREARRAY_DLL_LOCAL void SET_VECTOR_ELT(const SEXP &x, R_xlen_t i, const SEXP &v);
#define SET_ELEMENT    SET_VECTOR_ELT

/// scalars: None is a missing value
COREARRAY_DLL_LOCAL int Rf_asInteger(const SEXP &x);
COREARRAY_DLL_LOCAL int Rf_asLogical(const SEXP &x);
COREARRAY_DLL_LOCAL double Rf_asReal(const SEXP &x);
inline static SEXP Rf_ScalarInteger(int v)
	{ return SEXP::steal(PyLong_FromLong(v)); }
inline static SEXP Rf_ScalarReal(double v)
	{ return SEXP::steal(PyFloat_FromDouble(v)); }
inline static SEXP Rf_ScalarLogical(int v)
	{ return SEXP::steal(PyBool_FromLong(v)); }

/// type conversion of an array
COREARRAY_DLL_LOCAL SEXP AS_INTEGER(const SEXP &x);
COREARRAY_DLL_LOCAL SEXP AS_LOGICAL(const SEXP &x);
COREARRAY_DLL_LOCAL SEXP AS_CHARACTER(const SEXP &x);


// ===========================================================
// The GDS interface
// ===========================================================

#define GDS_R_READ_DEFAULT_MODE      0x00
#define GDS_R_READ_ALLOW_RAW_TYPE    0x01
#define GDS_R_READ_ALLOW_SP_MATRIX   0x10

/// read a GDS node, return a NumPy array with the data type of the node
///     (UseMode is not used)
COREARRAY_DLL_LOCAL SEXP GDS_R_Array_Read(PdAbstractArray Obj,
	const C_Int32 *Start, const C_Int32 *Length,
	const C_BOOL *const Selection[], C_UInt32 UseMode);

inline static C_BOOL GDS_R_Is_Logical(PdGDSObj Obj)
	{ return GDS_Is_RLogical(Obj); }
inline static C_BOOL GDS_R_Is_Factor(PdGDSObj Obj)
	{ return GDS_Is_RFactor(Obj); }

/// get the GDS node by a path, the node ID is not used in Python
COREARRAY_DLL_LOCAL C_BOOL GDS_Node_Load(PdGDSObj Node, int NodeID,
	const char *Path, PdGDSFile File, PdGDSObj *OutNode, int *OutNodeID);
/// unload a GDS node from memory; not available in the C API of pycorearray
///     yet, so it does nothing
inline static void GDS_Node_Unload(PdGDSObj Node) { }

/// a sparse matrix of [nrow, ncol] in R with the compressed sparse columns
///     x, i & p, i.e., scipy.sparse.csr_matrix with the shape (ncol, nrow)
COREARRAY_DLL_LOCAL SEXP GDS_New_SpCMatrix2(const SEXP &x, const SEXP &i,
	const SEXP &p, int nrow, int ncol);

/// variable-length data: pyseqarray.VarData(length, data)
COREARRAY_DLL_LOCAL SEXP PyNewVarData(const SEXP &length, const SEXP &data);

/// the Python objects set in pyseqarray.ccall.SEQ_Pkg_Init()
extern PyObject *Py_VarDataClass;    ///< pyseqarray.VarData
extern PyObject *Py_NewSparseFunc;   ///< pyseqarray._new_sparse()


// ===========================================================
// Functions called from Python
// ===========================================================

/// the Python exception for the C++ exception being handled, return NULL
COREARRAY_DLL_LOCAL PyObject *PyErrFromException();
/// the value returned to Python
COREARRAY_DLL_LOCAL PyObject *PyReturn(SEXP &rv);

#define PY_ARG(i)    SEXP::borrow(PyTuple_GET_ITEM(args, i))

/// define py_NAME(self, args) calling NAME() with n arguments
#define PY_EXPORT_N(n, name, call)    \
	COREARRAY_DLL_LOCAL PyObject *py_##name(PyObject *self, PyObject *args) \
	{ \
		if (PyTuple_GET_SIZE(args) != n) \
		{ \
			PyErr_Format(PyExc_TypeError, "%s() requires %d argument(s).", \
				#name, n); \
			return NULL; \
		} \
		try { \
			SEXP rv = call; \
			return PyReturn(rv); \
		} catch (...) { \
			return PyErrFromException(); \
		} \
	}

#define PY_EXPORT0(name)    PY_EXPORT_N(0, name, name())
#define PY_EXPORT1(name)    PY_EXPORT_N(1, name, name(PY_ARG(0)))
#define PY_EXPORT2(name)    PY_EXPORT_N(2, name, name(PY_ARG(0), PY_ARG(1)))
#define PY_EXPORT3(name)    PY_EXPORT_N(3, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2)))
#define PY_EXPORT4(name)    PY_EXPORT_N(4, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2), PY_ARG(3)))
#define PY_EXPORT5(name)    PY_EXPORT_N(5, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2), PY_ARG(3), PY_ARG(4)))
#define PY_EXPORT6(name)    PY_EXPORT_N(6, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2), PY_ARG(3), PY_ARG(4), PY_ARG(5)))
#define PY_EXPORT7(name)    PY_EXPORT_N(7, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2), PY_ARG(3), PY_ARG(4), PY_ARG(5), PY_ARG(6)))
#define PY_EXPORT9(name)    PY_EXPORT_N(9, name, name(PY_ARG(0), PY_ARG(1), \
	PY_ARG(2), PY_ARG(3), PY_ARG(4), PY_ARG(5), PY_ARG(6), PY_ARG(7), \
	PY_ARG(8)))

/// the entry of py_NAME() in the method table of the module
#define PY_METHOD(name)    \
	{ #name, (PyCFunction)py_##name, METH_VARARGS, NULL }
/// declare py_NAME()
#define PY_DECLARE(name)    \
	COREARRAY_DLL_LOCAL PyObject *py_##name(PyObject *self, PyObject *args);


#endif /* _HEADER_PY_SEQARRAY_ */
