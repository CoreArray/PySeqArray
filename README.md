pyseqarray: data manipulation of whole-genome sequencing variants with GDS files in Python
===

[![CI](https://github.com/CoreArray/pyseqarray/actions/workflows/ci.yml/badge.svg)](https://github.com/CoreArray/pyseqarray/actions/workflows/ci.yml)
[![PyPI](https://img.shields.io/pypi/v/pyseqarray.svg)](https://pypi.org/project/pyseqarray/)

![GPLv3](http://www.gnu.org/graphics/gplv3-88x31.png)
[GNU General Public License, GPLv3](https://www.gnu.org/licenses/gpl-3.0.html)

v0.2, renamed from `PySeqArray` in Dec 2026 (v0.1 was `PySeqArray`, from 2017)


## Features

Data management of whole-genome sequence variant calls with thousands of individuals: genotypic data (e.g., SNVs, indels and structural variation calls) and annotations in SeqArray files are stored in an array-oriented and compressed manner, with efficient data access using the Python programming language.

The SeqArray format is built on top of Genomic Data Structure (GDS) data format, and defines required data structure. GDS is a flexible and portable data container with hierarchical structure to store multiple scalable array-oriented data sets. It is suited for large-scale datasets, especially for data which are much larger than the available random-access memory. It also offers the efficient operations specifically designed for integers of less than 8 bits, since a diploid genotype usually occupies fewer bits than a byte. Data compression and decompression are available with relatively efficient random access.

The C++ kernels are ported from the [SeqArray](http://bioconductor.org/packages/SeqArray) R package (v1.55.1), and the results are tested against those of the R package. The current version reads SeqArray files; please use the R package to create a SeqArray file, e.g., from a VCF file with `seqVCF2GDS()`.


## Installation

```sh
pip install pyseqarray
```

Wheels are available for Linux (x86_64, aarch64) and macOS (x86_64, arm64). On
other platforms, pip builds pyseqarray from source, and a C++ compiler is
needed.

The development version on GitHub:

```sh
pip install git+https://github.com/CoreArray/pyseqarray.git
```

Or, from a checkout, build the extension in place:

```sh
pip install "pycorearray>=0.2.2" "numpy>=2.0" setuptools pytest scipy
python3 setup.py build_ext --inplace
python3 -m pytest tests/
```


## Prerequisites

Python 3.10 or later, on Linux or macOS

NumPy 1.25 or later

[pycorearray](https://github.com/CoreArray/pycorearray) 0.2.2 or later (renamed from `pygds`)

SciPy is optional, for the sparse matrices of `get_data('$dosage_sp')`


## Citation

#### Original paper (implemented in an [R/Bioconductor](http://bioconductor.org/packages/SeqArray) package):

Zheng X, Gogarten S, Lawrence M, Stilp A, Conomos M, Weir BS, Laurie C, Levine D (2017). SeqArray -- A storage-efficient high-performance data format for WGS variant calls. *Bioinformatics*. [DOI: 10.1093/bioinformatics/btx145](http://dx.doi.org/10.1093/bioinformatics/btx145).


## Examples

### Open a file

```python
import numpy as np
import pyseqarray as ps

f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
f.show()
```

```
File: /.../pyseqarray/data/1KG_phase1_release_v3_chr22.gds (1.1M)
+    [  ] *
|--+ description   [  ] *
|--+ sample.id   { Str8 1092 LZMA_ra(10.5%), 914B } *
|--+ variant.id   { Int32 19773 LZMA_ra(8.39%), 6.5K } *
|--+ position   { Int32 19773 LZMA_ra(52.0%), 40.1K } *
|--+ chromosome   { Str8 19773 LZMA_ra(0.28%), 166B } *
|--+ allele   { Str8 19773 LZMA_ra(22.7%), 109.2K } *
|--+ genotype   [  ] *
|  |--+ data   { Bit2 19773x1092x2 LZMA_ra(8.17%), 861.8K } *
|  |--+ extra.index   { Int32 0x3 LZMA_ra, 19B } *
|  \--+ extra   { Int16 0 LZMA_ra, 19B }
|--+ phase   [  ]
|  |--+ data   { Bit1 19773x1092 LZMA_ra(0.02%), 550B } *
|  |--+ extra.index   { Int32 0x3 LZMA_ra, 19B } *
|  \--+ extra   { Bit1 0 LZMA_ra, 19B }
|--+ annotation   [  ]
|  |--+ id   { Str8 19773 LZMA_ra(35.2%), 75.2K } *
|  |--+ qual   { Float32 19773 LZMA_ra(3.62%), 2.8K } *
|  |--+ filter   { Int32,factor 19773 LZMA_ra(0.21%), 170B } *
|  |--+ info   [  ]
|  \--+ format   [  ]
\--+ sample.annotation   [  ]
   |--+ Family.ID   { Str8 1092 LZMA_ra(15.3%), 1.1K }
   |--+ Population   { Str8 1092 LZMA_ra(5.08%), 222B }
   |--+ Gender   { Str8 1092 LZMA_ra(5.85%), 386B }
   \--+ Ancestry   { Str8 1092 LZMA_ra(2.43%), 233B }
```

### Filters and data

```python
# the first 4 samples, and the variants in a region of chromosome 22
f.set_filter(sample_sel=slice(0, 4))
f.set_filter_chrom('22', from_bp=16050000, to_bp=16062000)

f.get_data('$chrom_pos_allele')
## array(['22:16051497_A_G', '22:16059752_G_A', '22:16060301_G_T',
##        '22:16060451_C_T', '22:16060995_G_A'], dtype=object)
f.get_data('genotype').shape    # variant x sample x ploidy
## (5, 4, 2)
f.get_data('$dosage')           # the dosages of the reference allele
## array([[2, 1, 1, 1],
##        [2, 1, 1, 2],
##        [2, 2, 2, 2],
##        [2, 2, 2, 2],
##        [2, 1, 1, 2]], dtype=int8)
f.reset_filter()
```

### Statistics

```python
f.allele_freq()                 # the reference allele frequencies
## array([0.69505495, 0.94322344, 0.99954212, ..., 0.99679487, 0.65842491,
##        0.91346154], shape=(19773,))
f.missing_rate(per_variant=False).shape
## (1092,)

# the variants with MAF >= 0.05 and missing rate <= 0.1
f.set_filter_cond(maf=0.05, missing_rate=0.1)
f.summary()['num_variant_sel']
## 3946
```

### Apply a function

```python
# variant by variant
f.apply('genotype', lambda x: np.mean(x == 0), as_is='float64')
## array([0.69505495, 0.94322344, 0.93864469, ..., 0.91163004, 0.65842491,
##        0.91346154], shape=(3946,))

# by blocks of variants, which is faster
f.block_apply('$dosage', lambda x: np.mean(x, axis=1) / 2, as_is='concat')
## array([0.69505495, 0.94322344, 0.93864469, ..., 0.91163004, 0.65842491,
##        0.91346154], shape=(3946,))

# with 4 processes; the function should be defined in a module
f.parallel(ps.SeqVarGDSFile.num_allele, ncpu=4, combine='concat')
## array([2, 2, 2, ..., 2, 2, 2], shape=(3946,), dtype=int32)

# or the argument 'parallel' of the built-in functions
f.allele_freq(parallel=4)
## array([0.69505495, 0.94322344, 0.93864469, ..., 0.91163004, 0.65842491,
##        0.91346154], shape=(3946,))
```

### Variant units

A unit is a set of variants, e.g., the variants in a sliding window or in a
gene:

```python
f.reset_filter()
units = f.unit_sliding_windows(win_size=100000, win_shift=50000)
units
## <SeqUnitList: 702 units (chr, start, end)>

# only the rare variants
rare = f.unit_filter_cond(units, maf=(0, 0.01))

# the number of variants in each unit; use 'parallel=4' for 4 processes
f.unit_apply(rare[:8], 'genotype', len, as_is='concat')
## array([3, 4, 1, 4, 5, 1, 1, 1])

# user-defined units with the indices of variants starting from 0
genes = ps.SeqUnitList([[0, 1, 2], [10, 11]], {'gene': ['g1', 'g2']})
f.unit_apply(genes, '$dosage_alt', lambda x: x.shape, as_is='list')
## [(3, 1092), (2, 1092)]
```

### Use the functions of pycorearray

An opened file is a `SeqVarGDSFile`, which is also a `pycorearray.gdsfile`, so
the functions of pycorearray for reading can be used with the same file. They
ignore the filter of samples and variants:

```python
f.set_filter(sample_sel=slice(0, 2))
f.get_data('sample.id')         # the selected samples
## array(['HG00096', 'HG00097'], dtype=object)

f.index('sample.id').read(start=[0], count=[4])
## array(['HG00096', 'HG00097', 'HG00099', 'HG00100'], dtype=object)
f.index('sample.annotation').ls()
## ['Family.ID', 'Population', 'Gender', 'Ancestry']
f.root().getattr()
## {'FileFormat': 'SEQ_ARRAY', 'FileVersion': 'v1.0'}

f.close()
```

### More examples

Python tutorial with SeqArray files: [docs/demo/tutorial.ipynb](https://github.com/CoreArray/pyseqarray/blob/master/docs/demo/tutorial.ipynb)

Python tutorial with multiprocessing: [docs/demo/tutorial_parallel.ipynb](https://github.com/CoreArray/pyseqarray/blob/master/docs/demo/tutorial_parallel.ipynb)


## For the users of the R package

| R (SeqArray) | Python (pyseqarray) |
|---|---|
| `seqOpen(fn)`, `seqClose(f)` | `f = ps.open(fn)`, `f.close()`, or `with ps.open(fn) as f:` |
| `seqExampleFileName()` | `ps.example_path()` |
| `seqSummary(f)` | `f.summary()` |
| `seqSetFilter(f, sample.id=, variant.id=)` | `f.set_filter(sample_id=, variant_id=)` |
| `seqSetFilter(f, sample.sel=, variant.sel=)` | `f.set_filter(sample_sel=, variant_sel=)` |
| `seqResetFilter(f)` | `f.reset_filter()` |
| `seqSetFilterChrom()`, `seqSetFilterPos()` | `f.set_filter_chrom()`, `f.set_filter_pos()` |
| `seqSetFilterAnnotID()`, `seqSetFilterCond()` | `f.set_filter_annot_id()`, `f.set_filter_cond()` |
| `seqGetFilter(f)` | `f.get_filter()` |
| `seqFilterPush(f)`, `seqFilterPop(f)` | `f.filter_push()`, `f.filter_pop()` |
| `seqGetData(f, "genotype")` | `f.get_data('genotype')` |
| `seqApply(f, "genotype", FUN, as.is="double")` | `f.apply('genotype', fun, as_is='float64')` |
| `seqBlockApply(f, "$dosage", FUN, as.is="unlist")` | `f.block_apply('$dosage', fun, as_is='concat')` |
| `seqParallel(4, f, FUN)` | `f.parallel(fun, ncpu=4)` |
| `seqNumAllele(f)`, `seqMissing(f)` | `f.num_allele()`, `f.missing_rate()` |
| `seqAlleleFreq(f)`, `seqAlleleCount(f)` | `f.allele_freq()`, `f.allele_count()` |
| `seqGetAF_AC_Missing(f)` | `f.af_ac_missing()` |
| `seqUnitSlidingWindows(f)` | `f.unit_sliding_windows()` |
| `seqUnitFilterCond(f, units)` | `f.unit_filter_cond(units)` |
| `seqUnitApply(f, units, "genotype", FUN)` | `f.unit_apply(units, 'genotype', fun)` |
| `seqUnitCreate(idx, desp)` | `ps.SeqUnitList(idx, desp)` |
| `seqUnitSubset(units, i)`, `seqUnitMerge(u1, u2)` | `units[i]`, `u1.merge(u2)` |
| `seqUnitSetDiff(u1, u2)` | `u1.set_diff(u2)`, or `u1.set_diff(u2, by='gene')` for the units of the same gene |

The differences from R:

- an index starts from 0, e.g., `variant_sel=[0, 1]` selects the first two
  variants, and `get_data('$variant_index')` starts from 0;
- the dimensions of an array are reversed, since a NumPy array is row-major:
  genotypes are (variant, sample, ploidy) and dosages are (variant, sample);
- a missing genotype, dosage or allele count is -1, a missing frequency is NaN;
- variable-length data are returned as `VarData(length, data)`.
