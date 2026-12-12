# The C++ sources

The C++ sources in this folder are ported from the SeqArray R package:

| | |
|---|---|
| Repository | https://github.com/zhengxwen/SeqArray |
| Version | 1.55.1 |
| Commit | `10267cee217cda62bc59c8dca26c339ed80b6e78` (2026-12-02) |

| File | Upstream file | |
|---|---|---|
| `vectorization.h`, `vectorization.cpp` | the same names | SIMD kernels |
| `Index.h`, `Index.cpp` | the same names | file information, selection, caches |
| `ReadByVariant.h`, `ReadByVariant.cpp` | the same names | `SEQ_Apply_Variant()` |
| `ReadByUnit.cpp` | the same name | `SEQ_Unit_SlidingWindows()` |
| `GetData.cpp` | the same name | `SEQ_GetData()`, `SEQ_BApply_Variant()` |
| `Methods.cpp` | the same name | allele frequencies, missing rates, `SEQ_FindMatchIndex()` |
| `SeqArray.cpp` | the same name | open and close, filters, summary |
| `PySeqArray.h`, `PySeqArray.cpp` | none | the R C API on top of Python and NumPy, and the module `pyseqarray.ccall` |
| `LinkGDS.c` | none | the C interface of pycorearray |


## Merging a change of the R package

`PySeqArray.h` provides the part of the R C API which is used by the sources,
so that they stay close to the R package:

```sh
git -C ../SeqArray diff 10267ce HEAD -- src/Index.cpp src/Methods.cpp ...
diff ../SeqArray/src/Methods.cpp src/Methods.cpp
```

Update the version and the commit in this file after merging, and run
`Rscript tools/make_golden.R` with the new version of SeqArray to update the
reference values in `tests/data/golden.gds`.


## Conventions

- `SEXP` is a reference-counted handle of a Python object: `PROTECT()` and
  `UNPROTECT()` do nothing, and a C++ exception releases the objects.
- An array is a NumPy array with the same memory layout as in R, i.e., the
  dimensions are reversed: `[ploidy, sample, variant]` in R is
  `(variant, sample, ploidy)` in Python.
- A logical vector is an array of bool (1 byte), not `int` as in R.
- `NA_INTEGER` is -1 and `NA_RAW` is 0xFF (-1 in int8), so that a missing
  genotype or dosage is always -1. A missing value of int32 read from a GDS
  node is still `INT_MIN`.
- Indices given to the C functions start from 1 as in R (they are converted in
  `pyseqarray/__init__.py`), and the returned indices start from 0.
- `COREARRAY_TRY` and `COREARRAY_CATCH` are redefined, and
  `PY_EXPORTn(FUNCTION)` defines the Python function and converts a C++
  exception to a Python exception.


## Differences from the R package

- Genotypes are always int8 if they are stored in a byte (`.useraw=NA` in R).
- `SEQ_SetSpaceSample2()`: the selected samples are wrong in R (1.55.1) when
  `sample.sel` is a raw vector and `action="intersect"`, since the pointer of
  the selection is not increased in the loop; it is fixed here.
- `FC_AC_Allele()`: a missing allele is checked, as in `FC_AF_Allele()`.
- `SEQ_Unit_SlidingWindows()`: the indices of all windows are empty in R
  (1.55.1) when `dup.rm=FALSE`; they are returned here.

The R code of units is rewritten in `pyseqarray/__init__.py`, and it differs
from R (1.55.1) in these cases:

- `seqUnitSlidingWindows()`: the positions are not sorted in R if they are not
  in ascending order and the first position is less than the last one, since
  the condition `!is.unsorted(pos)` is reversed, and then the variants are in
  wrong windows.
- `seqUnitFilterCond()`: with a variant whose genotypes are all missing, R gives
  an error or NA in the indices; the variant is excluded here if there is any
  threshold of MAF or MAC. `minsize` is ignored in R if no variant is excluded.
- `seqUnitSetDiff()`: R matches the names of the two lists, and only the first
  unit with the name is used, e.g., the units of sliding windows have the same
  name 'chr1'; there is an error without names. `SeqUnitList.set_diff()` removes
  the variants of all units, or of the units with the same value in a column.


## Not ported

- `ReadBySample.cpp`: `seqApply(, margin="by.sample")`
- the conversion of file formats (`ConvVCF2GDS.cpp`, `ConvGDS2VCF.cpp`, ...),
  and the functions modifying a file
- `seqGet2bGeno()` (packed genotypes) and `seqDigest()`
- `SEQ_SplitSelectionX()` (load balancing in `seqParallel()`), and the progress
  information of multiple processes
- writing the output of `seqApply()` to a connection or a GDS node
- reading a sparse GDS node as a sparse matrix
