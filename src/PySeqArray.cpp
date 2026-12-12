// ===========================================================
//
// PySeqArray.cpp: the Python binding of the SeqArray C++ sources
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

// import the NumPy C API in this file only
#define PYSEQARRAY_IMPORT_ARRAY

#include "Index.h"

using namespace std;
using namespace SeqArray;


// ===========================================================
// Exceptions and output
// ===========================================================

COREARRAY_DLL_LOCAL void Rf_error(const char *fmt, ...)
{
	char buf[4096];
	va_list args;
	va_start(args, fmt);
	vsnprintf(buf, sizeof(buf), fmt, args);
	va_end(args);
	throw ErrSeqArray(string(buf));
}

COREARRAY_DLL_LOCAL void Rf_warning(const char *fmt, ...)
{
	char buf[4096];
	va_list args;
	va_start(args, fmt);
	vsnprintf(buf, sizeof(buf), fmt, args);
	va_end(args);
	// the warning is an exception if warnings.simplefilter('error')
	if (PyErr_WarnEx(PyExc_RuntimeWarning, buf, 1) < 0)
		throw ErrPython();
}

COREARRAY_DLL_LOCAL void Rprintf(const char *fmt, ...)
{
	char buf[4096];
	va_list args;
	va_start(args, fmt);
	vsnprintf(buf, sizeof(buf), fmt, args);
	va_end(args);
	// PySys_WriteStdout() truncates the text over 1000 bytes
	PyObject *out = PySys_GetObject("stdout");  // borrowed reference
	if (out && (out != Py_None))
	{
		PyObject *rv = PyObject_CallMethod(out, "write", "s", buf);
		if (rv)
		{
			Py_DECREF(rv);
			rv = PyObject_CallMethod(out, "flush", NULL);
		}
		if (!rv) throw ErrPython();
		Py_DECREF(rv);
	}
}

COREARRAY_DLL_LOCAL PyObject *PyErrFromException()
{
	try {
		throw;
	}
	catch (ErrPython &E) {
		if (!PyErr_Occurred())
			PyErr_SetString(PyExc_RuntimeError, "unknown error!");
	}
	catch (std::exception &E) {
		// keep a pending exception, e.g., KeyboardInterrupt
		if (!PyErr_Occurred())
			PyErr_SetString(PyExc_RuntimeError, E.what());
	}
	catch (const char *E) {
		if (!PyErr_Occurred())
			PyErr_SetString(PyExc_RuntimeError, E);
	}
	catch (...) {
		if (!PyErr_Occurred())
			PyErr_SetString(PyExc_RuntimeError, "unknown error!");
	}
	return NULL;
}

COREARRAY_DLL_LOCAL PyObject *PyReturn(SEXP &rv)
{
	if (PyErr_Occurred()) return NULL;
	if (!rv) Py_RETURN_NONE;
	return rv.release();
}


// ===========================================================
// R objects
// ===========================================================

COREARRAY_DLL_LOCAL SEXPTYPE TYPEOF(const SEXP &x)
{
	PyObject *o = x.get();
	if (!o || (o == Py_None)) return NILSXP;
	if (PyArray_Check(o))
	{
		PyArrayObject *a = (PyArrayObject*)o;
		const int tp = PyArray_TYPE(a);
		const npy_intp size = PyArray_ITEMSIZE(a);
		if (PyTypeNum_ISBOOL(tp))
			return LGLSXP;
		else if (PyTypeNum_ISSIGNED(tp))
			return (size==4) ? INTSXP : ((size==1) ? RAWSXP : ANYSXP);
		else if (PyTypeNum_ISUNSIGNED(tp))
			return (size==1) ? RAWSXP : ANYSXP;
		else if (PyTypeNum_ISFLOAT(tp))
			return (size==8) ? REALSXP : ANYSXP;
		else if (PyTypeNum_ISOBJECT(tp))
			return STRSXP;
		else
			return ANYSXP;
	}
	if (PyUnicode_Check(o)) return STRSXP;
	if (PyList_Check(o) || PyTuple_Check(o)) return VECSXP;
	if (PyBool_Check(o)) return LGLSXP;
	if (PyLong_Check(o)) return INTSXP;
	if (PyFloat_Check(o)) return REALSXP;
	return ANYSXP;
}

COREARRAY_DLL_LOCAL R_xlen_t XLENGTH(const SEXP &x)
{
	PyObject *o = x.get();
	if (!o || (o == Py_None)) return 0;
	if (PyArray_Check(o)) return PyArray_SIZE((PyArrayObject*)o);
	if (PyList_Check(o)) return PyList_GET_SIZE(o);
	if (PyTuple_Check(o)) return PyTuple_GET_SIZE(o);
	return 1;
}

/// a new array, STRSXP is initialized with empty strings as in R
static SEXP new_array(SEXPTYPE type, int ndim, npy_intp dims[])
{
	int tp;
	switch (type)
	{
		case INTSXP:  tp = NPY_INT32; break;
		case REALSXP: tp = NPY_FLOAT64; break;
		case RAWSXP:  tp = NPY_INT8; break;
		case LGLSXP:  tp = NPY_BOOL; break;
		case STRSXP:  tp = NPY_OBJECT; break;
		default:
			throw ErrSeqArray("Invalid type (%d) in new_array().", (int)type);
	}
	SEXP rv = SEXP::steal(PyArray_SimpleNew(ndim, dims, tp));
	if (type == STRSXP)
	{
		SEXP s = Rf_mkCharLen("", 0);
		PyObject **p = (PyObject**)PyArray_DATA(PYARRAY(rv));
		for (npy_intp n=PyArray_SIZE(PYARRAY(rv)); n > 0; n--, p++)
		{
			PyObject *old = *p;
			Py_INCREF(s.get());
			*p = s.get();
			Py_XDECREF(old);
		}
	}
	return rv;
}

COREARRAY_DLL_LOCAL SEXP Rf_allocVector(SEXPTYPE type, R_xlen_t n)
{
	if (type == VECSXP)
	{
		SEXP rv = SEXP::steal(PyList_New(n));
		for (R_xlen_t i=0; i < n; i++)
		{
			Py_INCREF(Py_None);
			PyList_SET_ITEM(rv.get(), i, Py_None);
		}
		return rv;
	} else {
		npy_intp dims[1] = { n };
		return new_array(type, 1, dims);
	}
}

COREARRAY_DLL_LOCAL SEXP Rf_allocMatrix(SEXPTYPE type, int nrow, int ncol)
{
	npy_intp dims[2] = { ncol, nrow };
	return new_array(type, 2, dims);
}

COREARRAY_DLL_LOCAL SEXP Rf_alloc3DArray(SEXPTYPE type, int nrow, int ncol,
	int nface)
{
	npy_intp dims[3] = { nface, ncol, nrow };
	return new_array(type, 3, dims);
}

COREARRAY_DLL_LOCAL SEXP PyArray_NewLike(const SEXP &x, int ndim,
	const npy_intp dims[])
{
	PyArray_Descr *d = PyArray_DESCR(PYARRAY(x));
	Py_INCREF(d);  // PyArray_NewFromDescr() steals a reference to d
	return SEXP::steal(PyArray_NewFromDescr(&PyArray_Type, d, ndim,
		(npy_intp*)dims, NULL, NULL, 0, NULL));
}

COREARRAY_DLL_LOCAL void SET_DIM(const SEXP &x, const SEXP &dim)
{
	const int n = Rf_length(dim);
	if ((n < 1) || (n > 8))
		throw ErrSeqArray("Invalid 'dim' in SET_DIM().");
	npy_intp d[8];
	const int *p = INTEGER(dim);
	for (int i=0; i < n; i++) d[i] = p[n-1-i];
	PyArray_Dims nd = { d, n };
	SEXP::steal(PyArray_Resize(PYARRAY(x), &nd, 0, NPY_CORDER));
}

COREARRAY_DLL_LOCAL SEXP GET_DIM(const SEXP &x)
{
	if (!PyIsArray(x)) return R_NilValue;
	const int n = PyArray_NDIM(PYARRAY(x));
	if (n < 2) return R_NilValue;
	SEXP rv = NEW_INTEGER(n);
	int *p = INTEGER(rv);
	const npy_intp *d = PyArray_DIMS(PYARRAY(x));
	for (int i=0; i < n; i++) p[i] = (int)d[n-1-i];
	return rv;
}

COREARRAY_DLL_LOCAL SEXP Rf_mkCharLen(const char *s, size_t len)
{
	return SEXP::steal(PyUnicode_DecodeUTF8(s, len, "replace"));
}

COREARRAY_DLL_LOCAL SEXP Rf_mkString(const char *s)
{
	SEXP rv = NEW_CHARACTER(1);
	SET_STRING_ELT(rv, 0, Rf_mkChar(s));
	return rv;
}

COREARRAY_DLL_LOCAL SEXP STRING_ELT(const SEXP &x, R_xlen_t i)
{
	PyObject *o = x.get();
	if (o && PyArray_Check(o) && PyArray_ISOBJECT((PyArrayObject*)o))
	{
		PyObject *v = ((PyObject**)PyArray_DATA((PyArrayObject*)o))[i];
		return SEXP::borrow(v ? v : Py_None);
	} else if (o && PyUnicode_Check(o))
	{
		return x;
	} else if (o && PyList_Check(o))
	{
		return SEXP::borrow(PyList_GET_ITEM(o, i));
	} else if (o && PyTuple_Check(o))
	{
		return SEXP::borrow(PyTuple_GET_ITEM(o, i));
	} else
		throw ErrSeqArray("Not a str object or an array of str objects.");
}

COREARRAY_DLL_LOCAL void SET_STRING_ELT(const SEXP &x, R_xlen_t i,
	const SEXP &v)
{
	PyObject **p = (PyObject**)PyArray_DATA(PYARRAY(x)) + i;
	PyObject *old = *p;
	Py_XINCREF(v.get());
	*p = v.get();
	Py_XDECREF(old);
}

COREARRAY_DLL_LOCAL const char *CHAR(const SEXP &x)
{
	PyObject *o = x.get();
	if (o && PyUnicode_Check(o))
	{
		const char *s = PyUnicode_AsUTF8(o);
		if (!s) throw ErrPython();
		return s;
	} else if (o && PyBytes_Check(o))
	{
		return PyBytes_AS_STRING(o);
	} else
		throw ErrSeqArray("Not a str object.");
}

COREARRAY_DLL_LOCAL SEXP VECTOR_ELT(const SEXP &x, R_xlen_t i)
{
	PyObject *o = x.get();
	if (o && PyList_Check(o))
		return SEXP::borrow(PyList_GET_ITEM(o, i));
	else if (o && PyTuple_Check(o))
		return SEXP::borrow(PyTuple_GET_ITEM(o, i));
	else
		throw ErrSeqArray("Not a list or tuple.");
}

COREARRAY_DLL_LOCAL void SET_VECTOR_ELT(const SEXP &x, R_xlen_t i,
	const SEXP &v)
{
	PyObject *o = v.get() ? v.get() : Py_None;
	Py_INCREF(o);
	// PyList_SetItem() steals a reference to o
	if (PyList_SetItem(x.get(), i, o) < 0) throw ErrPython();
}

/// the first element of an array as a Python scalar, or the object itself
static SEXP as_scalar(const SEXP &x)
{
	PyObject *o = x.get();
	if (o && PyArray_Check(o))
	{
		PyArrayObject *a = (PyArrayObject*)o;
		if (PyArray_SIZE(a) < 1) return R_NilValue;
		return SEXP::steal(PyArray_GETITEM(a, (const char*)PyArray_DATA(a)));
	}
	return x;
}

COREARRAY_DLL_LOCAL int Rf_asInteger(const SEXP &x)
{
	SEXP v = as_scalar(x);
	if (Rf_isNull(v)) return NA_INTEGER;
	long rv;
	if (PyFloat_Check(v.get()))
		rv = (long)PyFloat_AsDouble(v.get());
	else
		rv = PyLong_AsLong(v.get());
	if ((rv == -1) && PyErr_Occurred()) throw ErrPython();
	return (int)rv;
}

COREARRAY_DLL_LOCAL int Rf_asLogical(const SEXP &x)
{
	SEXP v = as_scalar(x);
	if (Rf_isNull(v)) return NA_LOGICAL;
	int rv = PyObject_IsTrue(v.get());
	if (rv < 0) throw ErrPython();
	return rv;
}

COREARRAY_DLL_LOCAL double Rf_asReal(const SEXP &x)
{
	SEXP v = as_scalar(x);
	if (Rf_isNull(v)) return NA_REAL;
	double rv = PyFloat_AsDouble(v.get());
	if ((rv == -1) && PyErr_Occurred()) throw ErrPython();
	return rv;
}

COREARRAY_DLL_LOCAL SEXP AS_INTEGER(const SEXP &x)
{
	if (Rf_isInteger(x)) return x;
	return SEXP::steal(PyArray_FROM_OTF(x.get(), NPY_INT32,
		NPY_ARRAY_IN_ARRAY | NPY_ARRAY_FORCECAST));
}

COREARRAY_DLL_LOCAL SEXP AS_LOGICAL(const SEXP &x)
{
	if (Rf_isLogical(x)) return x;
	return SEXP::steal(PyArray_FROM_OTF(x.get(), NPY_BOOL,
		NPY_ARRAY_IN_ARRAY | NPY_ARRAY_FORCECAST));
}

COREARRAY_DLL_LOCAL SEXP AS_CHARACTER(const SEXP &x)
{
	if (PyIsArray(x) && PyArray_ISOBJECT(PYARRAY(x))) return x;
	// numpy.asarray(x).astype(str).astype(object)
	SEXP a = SEXP::steal(PyArray_FROM_O(x.get()));
	SEXP s = SEXP::steal(PyObject_CallMethod(a.get(), "astype", "s", "U"));
	return SEXP::steal(PyObject_CallMethod(s.get(), "astype", "s", "O"));
}


// ===========================================================
// The GDS interface
// ===========================================================

COREARRAY_DLL_LOCAL SEXP GDS_R_Array_Read(PdAbstractArray Obj,
	const C_Int32 *Start, const C_Int32 *Length,
	const C_BOOL *const Selection[], C_UInt32 UseMode)
{
	// reading nothing from a variable-length string array fails in
	// pycorearray (<= v0.2.1), so an empty selection is handled here
	const int ndim = GDS_Array_DimCnt(Obj);
	if (ndim > 0)
	{
		vector<C_Int32> dm(ndim);
		vector<npy_intp> cnt(ndim);
		GDS_Array_GetDim(Obj, &dm[0], ndim);
		bool empty = false;
		for (int i=0; i < ndim; i++)
		{
			const int len = Length ? Length[i] : dm[i];
			npy_intp n = len;
			if (Selection && Selection[i])
			{
				const C_BOOL *s = Selection[i];
				n = 0;
				for (int j=0; j < len; j++) if (s[j]) n++;
			}
			cnt[i] = n;
			if (n <= 0) empty = true;
		}
		if (empty)
		{
			int tp;
			if (GDS_Is_RLogical(Obj))
				tp = NPY_BOOL;
			else if (GDS_Is_RFactor(Obj))
				tp = NPY_OBJECT;
			else {
				switch (GDS_Array_GetSVType(Obj))
				{
					case svInt8:    tp = NPY_INT8; break;
					case svUInt8:   tp = NPY_UINT8; break;
					case svInt16:   tp = NPY_INT16; break;
					case svUInt16:  tp = NPY_UINT16; break;
					case svInt32: case svCustomInt: case svCustomUInt:
						tp = NPY_INT32; break;
					case svUInt32:  tp = NPY_UINT32; break;
					case svInt64:   tp = NPY_INT64; break;
					case svUInt64:  tp = NPY_UINT64; break;
					case svFloat32: tp = NPY_FLOAT; break;
					case svFloat64: case svCustomFloat:
						tp = NPY_DOUBLE; break;
					case svStrUTF8: case svStrUTF16: case svCustomStr:
						tp = NPY_OBJECT; break;
					default:
						throw ErrSeqArray("Data type is not supported.");
				}
			}
			return SEXP::steal(PyArray_ZEROS(ndim, &cnt[0], tp, 0));
		}
	}
	// variable-length integers (VL_Int) are int32 as in R, so that a missing
	// value is the same as the one stored in the file (INT_MIN)
	C_SVType SV = GDS_Array_GetSVType(Obj);
	if ((SV==svCustomInt || SV==svCustomUInt) && !GDS_Is_RLogical(Obj) &&
			!GDS_Is_RFactor(Obj))
		SV = svInt32;
	else
		SV = svCustom;  // according to the type of Obj
	return SEXP::steal(GDS_Py_Array_Read(Obj, Start, Length, Selection, SV));
}

COREARRAY_DLL_LOCAL C_BOOL GDS_Node_Load(PdGDSObj Node, int NodeID,
	const char *Path, PdGDSFile File, PdGDSObj *OutNode, int *OutNodeID)
{
	if (!Node)
	{
		PdGDSFolder Root = GDS_File_Root(File);
		Node = Path ? GDS_Node_Path(Root, Path, TRUE) : Root;
	}
	if (OutNode) *OutNode = Node;
	if (OutNodeID) *OutNodeID = (NodeID >= 0) ? NodeID : 0;
	return TRUE;
}

PyObject *Py_VarDataClass = NULL;
PyObject *Py_NewSparseFunc = NULL;

COREARRAY_DLL_LOCAL SEXP GDS_New_SpCMatrix2(const SEXP &x, const SEXP &i,
	const SEXP &p, int nrow, int ncol)
{
	if (!Py_NewSparseFunc)
		throw ErrSeqArray("pyseqarray is not initialized.");
	return SEXP::steal(PyObject_CallFunction(Py_NewSparseFunc, "OOOii",
		x.get(), i.get(), p.get(), nrow, ncol));
}

COREARRAY_DLL_LOCAL SEXP PyNewVarData(const SEXP &length, const SEXP &data)
{
	if (!Py_VarDataClass)
		throw ErrSeqArray("pyseqarray is not initialized.");
	return SEXP::steal(PyObject_CallFunctionObjArgs(Py_VarDataClass,
		length.get(), data.get(), NULL));
}


// ===========================================================
// The module pyseqarray.ccall
// ===========================================================

// SeqArray.cpp
PY_DECLARE(SEQ_Pkg_Init)
PY_DECLARE(SEQ_File_Init)
PY_DECLARE(SEQ_File_Done)
PY_DECLARE(SEQ_FilterPushEmpty)
PY_DECLARE(SEQ_FilterPushLast)
PY_DECLARE(SEQ_FilterPop)
PY_DECLARE(SEQ_SetSpaceSample)
PY_DECLARE(SEQ_SetSpaceSample2)
PY_DECLARE(SEQ_SetSpaceVariant)
PY_DECLARE(SEQ_SetSpaceVariant2)
PY_DECLARE(SEQ_SetSpaceChrom)
PY_DECLARE(SEQ_SetSpaceAnnotID)
PY_DECLARE(SEQ_GetSpace)
PY_DECLARE(SEQ_SplitSelection)
PY_DECLARE(SEQ_Summary)
PY_DECLARE(SEQ_SummaryChrom)
PY_DECLARE(SEQ_ResetChrom)
PY_DECLARE(SEQ_ResetPosition)
PY_DECLARE(SEQ_ClearVarMap)
PY_DECLARE(SEQ_System)
PY_DECLARE(SEQ_Progress)
PY_DECLARE(SEQ_ProgressAdd)
// GetData.cpp
PY_DECLARE(SEQ_GetData)
PY_DECLARE(SEQ_BApply_Variant)
// ReadByVariant.cpp
PY_DECLARE(SEQ_Apply_Variant)
// ReadByUnit.cpp
PY_DECLARE(SEQ_Unit_SlidingWindows)
// Methods.cpp
PY_DECLARE(FC_Missing_PerVariant)
PY_DECLARE(FC_Missing_PerSamp)
PY_DECLARE(FC_Missing_DS_PerSamp)
PY_DECLARE(FC_Missing_SampVariant)
PY_DECLARE(FC_Missing_DS_SampVariant)
PY_DECLARE(FC_AF_SetIndex)
PY_DECLARE(FC_AF_SetAllele)
PY_DECLARE(FC_AF_List)
PY_DECLARE(FC_AF_Ref)
PY_DECLARE(FC_AF_DS_Ref)
PY_DECLARE(FC_AF_Index)
PY_DECLARE(FC_AF_DS_Index)
PY_DECLARE(FC_AF_Allele)
PY_DECLARE(FC_AF_DS_Allele)
PY_DECLARE(FC_AC_Ref)
PY_DECLARE(FC_AC_DS_Ref)
PY_DECLARE(FC_AC_Index)
PY_DECLARE(FC_AC_DS_Index)
PY_DECLARE(FC_AC_Allele)
PY_DECLARE(FC_AC_DS_Allele)
PY_DECLARE(FC_AlleleCount)
PY_DECLARE(FC_AF_AC_MISS_Init)
PY_DECLARE(FC_AF_AC_MISS_Geno)
PY_DECLARE(FC_AF_AC_MISS_DS)
PY_DECLARE(SEQ_FindMatchIndex)

extern "C"
{

static PyMethodDef module_methods[] = {
	PY_METHOD(SEQ_Pkg_Init),
	PY_METHOD(SEQ_File_Init),
	PY_METHOD(SEQ_File_Done),
	PY_METHOD(SEQ_FilterPushEmpty),
	PY_METHOD(SEQ_FilterPushLast),
	PY_METHOD(SEQ_FilterPop),
	PY_METHOD(SEQ_SetSpaceSample),
	PY_METHOD(SEQ_SetSpaceSample2),
	PY_METHOD(SEQ_SetSpaceVariant),
	PY_METHOD(SEQ_SetSpaceVariant2),
	PY_METHOD(SEQ_SetSpaceChrom),
	PY_METHOD(SEQ_SetSpaceAnnotID),
	PY_METHOD(SEQ_GetSpace),
	PY_METHOD(SEQ_SplitSelection),
	PY_METHOD(SEQ_Summary),
	PY_METHOD(SEQ_SummaryChrom),
	PY_METHOD(SEQ_ResetChrom),
	PY_METHOD(SEQ_ResetPosition),
	PY_METHOD(SEQ_ClearVarMap),
	PY_METHOD(SEQ_System),
	PY_METHOD(SEQ_Progress),
	PY_METHOD(SEQ_ProgressAdd),
	PY_METHOD(SEQ_GetData),
	PY_METHOD(SEQ_BApply_Variant),
	PY_METHOD(SEQ_Apply_Variant),
	PY_METHOD(SEQ_Unit_SlidingWindows),
	PY_METHOD(FC_Missing_PerVariant),
	PY_METHOD(FC_Missing_PerSamp),
	PY_METHOD(FC_Missing_DS_PerSamp),
	PY_METHOD(FC_Missing_SampVariant),
	PY_METHOD(FC_Missing_DS_SampVariant),
	PY_METHOD(FC_AF_SetIndex),
	PY_METHOD(FC_AF_SetAllele),
	PY_METHOD(FC_AF_List),
	PY_METHOD(FC_AF_Ref),
	PY_METHOD(FC_AF_DS_Ref),
	PY_METHOD(FC_AF_Index),
	PY_METHOD(FC_AF_DS_Index),
	PY_METHOD(FC_AF_Allele),
	PY_METHOD(FC_AF_DS_Allele),
	PY_METHOD(FC_AC_Ref),
	PY_METHOD(FC_AC_DS_Ref),
	PY_METHOD(FC_AC_Index),
	PY_METHOD(FC_AC_DS_Index),
	PY_METHOD(FC_AC_Allele),
	PY_METHOD(FC_AC_DS_Allele),
	PY_METHOD(FC_AlleleCount),
	PY_METHOD(FC_AF_AC_MISS_Init),
	PY_METHOD(FC_AF_AC_MISS_Geno),
	PY_METHOD(FC_AF_AC_MISS_DS),
	PY_METHOD(SEQ_FindMatchIndex),
	{ NULL, NULL, 0, NULL }
};

static struct PyModuleDef ModStruct =
{
	PyModuleDef_HEAD_INIT,
	"pyseqarray.ccall",  // name of module
	"C extension of pyseqarray",  // module documentation
	-1,  // the module keeps state in global variables
	module_methods
};

PyMODINIT_FUNC PyInit_ccall()
{
	// import the NumPy C API
	import_array();
	// import the C API of pycorearray
	if (import_pycorearray() < 0) return NULL;
	// create the module
	return PyModule_Create(&ModStruct);
}

} // extern "C"
