"""Python interface to SeqArray GDS files of whole-genome sequencing variants

A SeqArray file is a CoreArray Genomic Data Structure (GDS) file storing the
genotypes and annotations of sequencing variants; the same files are used by
the R/Bioconductor package SeqArray, and the C++ sources of this package are
ported from SeqArray. A file is opened as a `SeqVarGDSFile`, which is a
`pycorearray.gdsfile` with a filter of the selected samples and variants: the
data of the selected samples and variants are returned by `get_data()`,
`apply()`, `block_apply()` and the functions of allele frequencies and missing
rates.

Conventions different from the R package:

- an index starts from 0;
- the dimensions of an array are reversed, since a NumPy array is stored in
  row-major order: genotypes are an array of (variant, sample, ploidy) and
  dosages are an array of (variant, sample);
- a missing genotype or dosage is -1, in an array of int8 if possible; the
  missing value of a floating-point number is NaN, and that of a str is None;
  an integer in annotations is returned as it is stored in the file, e.g.,
  -2147483648 for a missing int32;
- variable-length data are returned as `VarData(length, data)`.

The examples in the documentation assume ``import numpy as np`` and
``import pyseqarray as ps``.

Examples
--------
>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
>>> f.set_filter(variant_sel=slice(0, 5), sample_sel=slice(0, 4))
>>> f.get_data('genotype').shape
(5, 4, 2)
>>> f.allele_freq()
array([0.625, 0.75 , 1.   , 1.   , 0.75 ])
>>> f.close()
"""

# import numpy
import numpy as np
# import os
import os
# others
import collections
import functools
import operator
import pickle
# import pycorearray
import pycorearray
# import c library
import pyseqarray.ccall as cc


## export version number
__version__ = '0.2.0.dev0'

__all__ = ['SeqVarGDSFile', 'SeqUnitList', 'VarData', 'SeqFilter', 'open',
	'example_path', 'system']



# ===========================================================================

VarData = collections.namedtuple('VarData', ['length', 'data'])
VarData.__doc__ = """Variable-length data

Variable-length data of the selected variants, e.g., 'annotation/info/AA'.

Attributes
----------
length : ndarray of int32
	the number of values for each selected variant
data : ndarray
	the values of all selected variants, the first dimension is sum(length);
	it is an array of (sum(length), sample) for 'annotation/format/'
"""

SeqFilter = collections.namedtuple('SeqFilter', ['sample_sel', 'variant_sel'])
SeqFilter.__doc__ = """The filter of a SeqArray file

Attributes
----------
sample_sel : ndarray of bool
	whether a sample is selected, for each sample in the file
variant_sel : ndarray of bool
	whether a variant is selected, for each variant in the file
"""


def _new_sparse(x, i, p, nrow, ncol):
	# called from the C code, a sparse matrix of (variant, sample)
	try:
		import scipy.sparse
	except ImportError:
		raise ImportError('scipy is required for a sparse matrix, '
			'e.g., pip install scipy') from None
	return scipy.sparse.csr_matrix((x, i, p), shape=(ncol, nrow))


# initialize the C library
cc.SEQ_Pkg_Init(VarData, _new_sparse)



# ===========================================================================

def example_path(filename=None):
	"""Example files

	Return a file name in the folder of example data.

	Parameters
	----------
	filename : str
		a file name in the folder of example data, or None for returning
		the path of example folder

	Returns
	-------
	str

	Examples
	--------
	>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
	>>> f.close()
	"""
	s = os.path.join(os.path.dirname(__file__), 'data')
	if filename is None:
		return s
	else:
		return os.path.join(s, filename)


def system():
	"""System configuration

	Get the configuration of the C library.

	Returns
	-------
	dict : {num_logical_core, compiler, compiler_flag} - the number of
	logical cores, the compiler, and the SIMD instructions used when the C
	library was compiled

	Examples
	--------
	>>> sorted(ps.system())
	['compiler', 'compiler_flag', 'num_logical_core']
	"""
	v = cc.SEQ_System()
	return { 'num_logical_core': v[0],
		'compiler': [ s for s in v[1].tolist() if s ],
		'compiler_flag': v[2].tolist() }


def open(filename, readonly=True, allow_dup=False):
	"""Open a SeqArray GDS file

	Open an existing SeqArray GDS file for reading or writing.

	Parameters
	----------
	filename : str
		the file name of an existing SeqArray GDS file, or a URL of a file
		on cloud storage (see pycorearray.cloud), which is read-only
	readonly : bool
		if True, the file is opened read-only; otherwise, it is allowed to
		write data to the file
	allow_dup : bool
		if True, it is allowed to open a GDS file with read-only mode when
		it has been opened in the same session

	Returns
	-------
	SeqVarGDSFile

	Examples
	--------
	>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
	>>> f.summary()['num_variant']
	19773
	>>> f.close()

	A file can be used in a with statement:

	>>> with ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds')) as f:
	...     f.get_data('sample.id')[:3]
	array(['HG00096', 'HG00097', 'HG00099'], dtype=object)
	"""
	f = SeqVarGDSFile()
	f.open(filename, readonly, allow_dup)
	return f



# ===========================================================================
# Internal functions

# the names of 'as_is' in the C code
_AS_IS = {
	'none': 'none', 'list': 'list',
	'int32': 'integer', 'int': 'integer', 'integer': 'integer',
	'float64': 'double', 'float': 'double', 'double': 'double',
	'str': 'character', 'character': 'character',
	'bool': 'logical', 'logical': 'logical',
	'int8': 'raw', 'raw': 'raw'
}

_VAR_INDEX = ('none', 'relative', 'absolute')


def _var_names(var_name):
	# a str, or a list of str for the C code
	if isinstance(var_name, str):
		return var_name
	v = list(var_name)
	if not v or not all(isinstance(s, str) for s in v):
		raise TypeError("'var_name' should be a str or a list of str.")
	return v


def _as_str_array(x, name):
	# a one-dimensional array of str objects, None is a missing value
	a = np.asarray(x, dtype=object).reshape(-1)
	rv = np.empty(a.shape, dtype=object)
	for i, v in enumerate(a):
		if v is None or isinstance(v, str):
			rv[i] = v
		elif isinstance(v, bytes):
			rv[i] = v.decode()
		elif isinstance(v, float) and v != v:
			rv[i] = None
		else:
			rv[i] = str(v)
	return rv


def _as_id_array(x, name):
	# IDs: a one-dimensional array of int32, float64 or str objects
	a = np.asarray(x)
	if a.ndim == 0:
		a = a.reshape(1)
	if a.ndim != 1:
		raise ValueError("'%s' should be one-dimensional." % name)
	k = a.dtype.kind
	if a.size == 0 and k == 'f':
		return np.empty(0, dtype=np.int32)
	if k in 'iu':
		if a.size > 0 and (a.min() < -2147483648 or a.max() > 2147483647):
			return np.ascontiguousarray(a, dtype=np.float64)
		return np.ascontiguousarray(a, dtype=np.int32)
	elif k == 'f':
		return np.ascontiguousarray(a, dtype=np.float64)
	elif k in 'USO':
		return _as_str_array(a, name)
	raise TypeError("'%s' should be numeric or str." % name)


def _as_selection(x, n, name):
	# a selection: an array of bool, or an array of int32 with the indices
	#   starting from 1 for the C code
	if isinstance(x, slice):
		x = np.arange(n, dtype=np.int32)[x]
	a = np.asarray(x)
	if a.ndim == 0:
		a = a.reshape(1)
	if a.ndim != 1:
		raise ValueError("'%s' should be one-dimensional." % name)
	k = a.dtype.kind
	if k == 'b':
		return np.ascontiguousarray(a, dtype=np.bool_)
	if a.size == 0:
		return np.empty(0, dtype=np.int32)
	if k not in 'iu':
		raise TypeError("'%s' should be an array of bool or indices." % name)
	a = a.astype(np.int64)
	if a.min() < -n or a.max() >= n:
		raise IndexError("'%s' is out of range." % name)
	a[a < 0] += n
	return np.ascontiguousarray(a + 1, dtype=np.int32)


def _match(x, table):
	# the index of the first match of x in table, -1 for no match
	rv = np.full(len(x), -1, dtype=np.int32)
	if len(table) > 0 and len(x) > 0:
		d = {}
		for i, v in enumerate(table.tolist()):
			d.setdefault(v, i)
		for i, v in enumerate(x.tolist()):
			rv[i] = d.get(v, -1)
	return rv


def _sorted_index(sel):
	# the index of each element of sel among the selected elements
	if sel.dtype.kind == 'b':
		return np.arange(np.count_nonzero(sel), dtype=np.int32)
	else:
		return np.unique(sel, return_inverse=True)[1].astype(np.int32)


def _combine(results, combine):
	# combine the results of the processes
	if combine is None or combine == 'list':
		return results
	elif combine == 'none':
		return None
	elif combine == 'concat':
		v = [ x for x in results if x is not None ]
		if not v:
			return None
		if isinstance(v[0], list):
			return [ x for r in v for x in r ]
		# a scalar is an array with one element
		return np.concatenate([ np.atleast_1d(x) for x in v ])
	elif callable(combine):
		return functools.reduce(combine, results)
	raise ValueError("'combine' should be None, 'list', 'concat', 'none' "
		"or a function.")


def _pair(x):
	# a threshold, or a pair of thresholds; None or NaN for no threshold
	if x is None: return (None, None)
	v = list(np.asarray(x, dtype=object).reshape(-1))
	if len(v) < 1 or len(v) > 2:
		raise ValueError('a threshold should be a number or a pair of numbers.')
	v = [ None if (k is None or k != k) else k for k in v ]
	return (v[0], v[1] if len(v) > 1 else None)


def _select_cond(v, maf, mac, missing_rate):
	# the variants satisfying the conditions, v: the minor allele frequencies,
	#   counts and missing rates; a missing MAF or MAC is not selected
	maf = _pair(maf); mac = _pair(mac); miss = _pair(missing_rate)
	if miss[1] is not None:
		raise ValueError("'missing_rate' should be a number.")
	sel = np.ones(len(v['af']), dtype=np.bool_)
	with np.errstate(invalid='ignore'):
		if mac[0] is not None: sel &= (mac[0] <= v['ac']) & (v['ac'] >= 0)
		if mac[1] is not None: sel &= (v['ac'] < mac[1]) & (v['ac'] >= 0)
		if maf[0] is not None: sel &= (maf[0] <= v['af'])
		if maf[1] is not None: sel &= (v['af'] < maf[1])
		if miss[0] is not None: sel &= (v['miss'] <= miss[0])
	return sel


def _parallel_worker(filename, sample_bits, variant_bits, split, index, ncpu,
		selection_flag, fun, args):
	# run in a child process: open the file, set the filter and call fun
	f = SeqVarGDSFile()
	f.open(filename, True, True)
	try:
		if sample_bits is not None:
			n = f._dim()[1]
			s = np.unpackbits(sample_bits, count=n).astype(np.bool_)
			cc.SEQ_SetSpaceSample2(f.fileid, s, False, False, False)
		if variant_bits is not None:
			n = f._dim()[2]
			s = np.unpackbits(variant_bits, count=n).astype(np.bool_)
			cc.SEQ_SetSpaceVariant2(f.fileid, s, False, False, False)
		flag = cc.SEQ_SplitSelection(f.fileid, split, index, ncpu,
			selection_flag)
		if selection_flag:
			return fun(f, flag, *args)
		else:
			return fun(f, *args)
	finally:
		f.close()


# ----  the functions running in a process, see SeqVarGDSFile.parallel()  ----

def _fc_missing(f, per_variant):
	# missing rates, see SeqVarGDSFile.missing_rate()
	gv = f._has_geno()
	nm = 'genotype' if gv else f._has_dosage()
	num = f._seldim()[1]
	if per_variant is None:
		ssum = np.zeros(num, dtype=np.int32)
		if gv:
			v = f._apply(nm, cc.FC_Missing_SampVariant, ssum, as_is='double')
		else:
			tmp = np.zeros(num, dtype=np.int32)
			v = f._apply(nm, cc.FC_Missing_DS_SampVariant, ssum, tmp,
				as_is='double')
		return (v, ssum)
	elif per_variant:
		return f._apply(nm, cc.FC_Missing_PerVariant, as_is='double')
	else:
		ssum = np.zeros(num, dtype=np.int32)
		if gv:
			f._apply(nm, cc.FC_Missing_PerSamp, ssum)
		else:
			tmp = np.zeros(num, dtype=np.int32)
			f._apply(nm, cc.FC_Missing_DS_PerSamp, ssum, tmp)
		return ssum


def _fc_af_ac(f, selflag, freq, ref, minor):
	# allele frequencies (freq=True) or allele counts, see
	#   SeqVarGDSFile.allele_freq() and SeqVarGDSFile.allele_count()
	gv = f._has_geno()
	nm = 'genotype' if gv else f._has_dosage()
	ploidy = f._ploidy()
	if freq:
		pfx = 'FC_AF_'; tp = 'double'
	else:
		pfx = 'FC_AC_'; tp = 'integer' if gv else 'double'
	if not gv: pfx += 'DS_'

	if ref is None:
		# for all alleles
		if not gv:
			raise ValueError("No 'genotype/data', try ref_allele=0.")
		fc = cc.FC_AF_List if freq else cc.FC_AlleleCount
		return f._apply(['genotype', '$num_allele'], fc, as_is='list',
			aslist=True)

	if isinstance(ref, int):
		# the index of allele
		cc.FC_AF_SetIndex(ref, minor, ploidy)
		if ref == 0:
			return f._apply(nm, getattr(cc, pfx + 'Ref'), as_is=tp)
		else:
			return f._apply([nm, '$num_allele'], getattr(cc, pfx + 'Index'),
				as_is=tp, aslist=True)

	# an allele for each selected variant
	if selflag is not None: ref = ref[selflag]
	if ref.dtype.kind == 'i':
		ref = np.ascontiguousarray(ref, dtype=np.int32)
		cc.FC_AF_SetIndex(ref, minor, ploidy)
		try:
			return f._apply([nm, '$num_allele'], getattr(cc, pfx + 'Index'),
				as_is=tp, aslist=True)
		finally:
			cc.FC_AF_SetIndex(0, False, ploidy)
	else:
		ref = np.ascontiguousarray(ref)
		cc.FC_AF_SetAllele(ref, minor, ploidy)
		try:
			return f._apply([nm, 'allele'], getattr(cc, pfx + 'Allele'),
				as_is=tp, aslist=True)
		finally:
			cc.FC_AF_SetAllele(None, False, ploidy)


def _fc_af_ac_miss(f, minor, alt):
	# allele frequency, allele count and missing rate, see
	#   SeqVarGDSFile.af_ac_missing()
	gv = f._has_geno()
	nm = 'genotype' if gv else f._has_dosage()
	m3 = np.zeros((f._seldim()[2], 3))
	cc.FC_AF_AC_MISS_Init(m3, f._ploidy(), minor, alt)
	f._apply(nm, cc.FC_AF_AC_MISS_Geno if gv else cc.FC_AF_AC_MISS_DS)
	return m3



# ===========================================================================

def _unit_index(x):
	# the variant indices of a unit: an array of int32 without negative values
	a = np.asarray(x)
	if a.ndim == 0:
		a = a.reshape(1)
	if a.ndim != 1:
		raise ValueError('the variant indices should be one-dimensional.')
	if a.size == 0:
		return np.empty(0, dtype=np.int32)
	if a.dtype.kind not in 'iu':
		raise TypeError('the variant indices should be integers.')
	if a.max() > 2147483647:
		raise ValueError('the variant indices are out of range.')
	return a[a >= 0].astype(np.int32)


def _unit_desp(desp, n):
	# the columns of the description: a dict of one-dimensional arrays
	if desp is None:
		return { 'id': np.arange(n, dtype=np.int32) }
	rv = {}
	for nm in desp.keys():    # a dict or pandas.DataFrame
		v = np.asarray(desp[nm])
		if v.dtype.kind == 'U':
			v = v.astype(object)
		if v.ndim != 1 or len(v) != n:
			raise ValueError("'%s' in 'desp' should be one-dimensional with "
				"the length of the units (%d)." % (nm, n))
		rv[nm] = v
	return rv


class SeqUnitList:
	"""
	A list of variant units

	A unit is a set of variants, e.g., the variants in a sliding window or in
	a gene, and the units can be overlapping.

	Parameters
	----------
	index : list of array_like
		the indices of variants in the file for each unit, starting from 0; a
		negative index is ignored, e.g., -1 in the indices returned by
		`SeqVarGDSFile.set_filter_pos(ret_idx=True)` for no match
	desp : dict or pandas.DataFrame
		the columns describing the units, each column has the length of
		`index`; if None, a column 'id' of 0, 1, 2, ... is used

	Attributes
	----------
	index : list of ndarray
		the indices of variants (int32) for each unit
	desp : dict of ndarray
		the columns describing the units, it can be converted to a data frame
		by `pandas.DataFrame(units.desp)`

	See Also
	--------
	SeqVarGDSFile.unit_sliding_windows : create units via sliding windows
	SeqVarGDSFile.unit_filter_cond : filter the variants in the units
	SeqVarGDSFile.unit_apply : apply a function to each unit

	Examples
	--------
	>>> units = ps.SeqUnitList([range(0, 10), [20, 21, 22]],
	...     {'gene': ['g1', 'g2']})
	>>> units
	<SeqUnitList: 2 units (gene)>
	>>> units.index[1]
	array([20, 21, 22], dtype=int32)
	>>> units.desp['gene']
	array(['g1', 'g2'], dtype=object)
	"""

	def __init__(self, index, desp=None):
		self.index = [ _unit_index(x) for x in index ]
		self.desp = _unit_desp(desp, len(self.index))

	def __len__(self):
		return len(self.index)

	def __repr__(self):
		n = len(self.index)
		return '<SeqUnitList: %d unit%s (%s)>' % (n, '' if n == 1 else 's',
			', '.join(str(s) for s in self.desp))

	def __getitem__(self, i):
		return self.subset(i)

	def subset(self, i):
		"""Get a subset of units

		`units[i]` is the same as `units.subset(i)`.

		Parameters
		----------
		i : int, slice or array_like
			the indices of units starting from 0, or an array of bool

		Returns
		-------
		SeqUnitList

		Examples
		--------
		>>> units = ps.SeqUnitList([[0, 1], [2], [3, 4, 5]])
		>>> units.subset([2, 0]).desp
		{'id': array([2, 0], dtype=int32)}
		>>> len(units[1:])
		2
		"""
		n = len(self.index)
		sel = _as_selection(i, n, 'i')
		if sel.dtype.kind == 'b':
			if len(sel) != n:
				raise ValueError("'i' should be an array of bool with the "
					"length %d." % n)
			sel = np.flatnonzero(sel)
		else:
			sel = sel - 1
		return SeqUnitList([ self.index[k] for k in sel ],
			{ nm: v[sel] for nm, v in self.desp.items() })

	def merge(self, *units):
		"""Merge with other lists of units

		Parameters
		----------
		*units : SeqUnitList
			the lists of units appended to this one, with the same columns in
			`desp`

		Returns
		-------
		SeqUnitList

		Examples
		--------
		>>> u1 = ps.SeqUnitList([[0, 1], [2]], {'gene': ['g1', 'g2']})
		>>> u2 = ps.SeqUnitList([[3, 4, 5]], {'gene': ['g3']})
		>>> u1.merge(u2).desp
		{'gene': array(['g1', 'g2', 'g3'], dtype=object)}
		"""
		lst = [ self ] + list(units)
		for u in lst:
			_check_units(u)
			if set(u.desp) != set(self.desp):
				raise ValueError("the columns of 'desp' should be the same.")
		return SeqUnitList([ x for u in lst for x in u.index ],
			{ nm: np.concatenate([ u.desp[nm] for u in lst ])
				for nm in self.desp })

	def set_diff(self, other, by=None, drop=True):
		"""Remove the variants of other units

		Parameters
		----------
		other : SeqUnitList
			the units whose variants are removed
		by : str
			if None, the variants in any unit of `other` are removed from all
			units; otherwise a column name in `desp`: only the variants in the
			units of `other` with the same value are removed, e.g., the same
			gene
		drop : bool
			if True, remove the units without any variant

		Returns
		-------
		SeqUnitList

		Examples
		--------
		>>> u1 = ps.SeqUnitList([[0, 1, 2], [3, 4]], {'gene': ['g1', 'g2']})
		>>> u2 = ps.SeqUnitList([[1, 3], [4]], {'gene': ['g1', 'g2']})
		>>> u1.set_diff(u2).index
		[array([0, 2], dtype=int32)]
		>>> u1.set_diff(u2, by='gene').index
		[array([0, 2], dtype=int32), array([3], dtype=int32)]
		"""
		_check_units(other)
		if by is None:
			v = np.unique(np.concatenate(other.index)) if other.index else []
			idx = [ x[~np.isin(x, v)] for x in self.index ]
		else:
			for u in (self, other):
				if by not in u.desp:
					raise ValueError("No column '%s' in 'desp'." % by)
			d = {}
			for k, x in zip(other.desp[by].tolist(), other.index):
				d.setdefault(k, []).append(x)
			idx = [ x[~np.isin(x, np.concatenate(d[k]))] if k in d else x
				for k, x in zip(self.desp[by].tolist(), self.index) ]
		rv = SeqUnitList(idx, self.desp)
		if drop:
			rv = rv.subset(np.array([ len(x) > 0 for x in idx ], dtype=np.bool_))
		return rv

	def summary(self):
		"""Summary of the units

		Returns
		-------
		dict : 'num_unit' - the number of units; 'num_variant' - the number of
		distinct variants; 'avg', 'median', 'min', 'max' and 'sd' - the number
		of variants in a unit

		Examples
		--------
		>>> v = ps.SeqUnitList([[0, 1, 2], [2, 3, 4, 5, 6]]).summary()
		>>> (v['num_unit'], v['num_variant'], v['avg'], v['max'])
		(2, 7, 4.0, 5)
		"""
		n = len(self.index)
		m = np.array([ len(x) for x in self.index ], dtype=np.int64)
		return { 'num_unit': n,
			'num_variant': len(np.unique(np.concatenate(self.index))) if n else 0,
			'avg': float(np.mean(m)) if n else float('nan'),
			'median': float(np.median(m)) if n else float('nan'),
			'min': int(m.min()) if n else None,
			'max': int(m.max()) if n else None,
			'sd': float(np.std(m, ddof=1)) if n > 1 else float('nan') }


def _check_units(units):
	if not isinstance(units, SeqUnitList):
		raise TypeError('SeqUnitList is required for the variant units.')


def _unit_block(f, index, param, fun, args, progress=None):
	# call fun for each unit, the filter of variants is changed
	var_name, pad_na, to_list, keep = param
	id = f.fileid
	rv = []
	for ii in index:
		cc.SEQ_SetSpaceVariant2(id, ii + 1, False, True, False)
		v = fun(f.get_data(var_name, pad_na, to_list), *args)
		if keep:
			rv.append(v)
		if progress is not None:
			cc.SEQ_ProgressAdd(progress, 1)
	return rv


# the state of a child process for SeqVarGDSFile.unit_apply()
_unit_state = None

def _unit_init(*state):
	global _unit_state
	_unit_state = { 'init': state, 'file': None }

def _unit_worker(index):
	# run in a child process: the file is opened once, an exception is raised
	#   in the parent process
	st = _unit_state
	filename, sample_bits, param, pkl = st['init']
	if st['file'] is None:
		st['fun'] = pickle.loads(pkl)
		f = SeqVarGDSFile()
		f.open(filename, True, True)
		st['file'] = f
		if sample_bits is not None:
			s = np.unpackbits(sample_bits, count=f._dim()[1]).astype(np.bool_)
			cc.SEQ_SetSpaceSample2(f.fileid, s, False, False, False)
		cc.SEQ_ClearVarMap(f.fileid)
	fun, args = st['fun']
	return _unit_block(st['file'], index, param, fun, args)



# ===========================================================================

class SeqVarGDSFile(pycorearray.gdsfile):
	"""
	Class for SeqArray GDS files, see `pyseqarray.open()`
	"""

	def __enter__(self):
		return self

	def __exit__(self, exc_type, exc_value, traceback):
		self.close()
		return False

	def create(self, filename, allow_dup=False):
		raise NotImplementedError(
			'Creating a SeqArray GDS file is not supported yet.')

	def open(self, filename, readonly=True, allow_dup=False):
		"""Open a SeqArray GDS file

		Open an existing SeqArray GDS file for reading or writing.

		Parameters
		----------
		filename : str
			the file name of an existing SeqArray GDS file, or a URL of a
			file on cloud storage (see pycorearray.cloud), which is read-only
		readonly : bool
			if True, the file is opened read-only; otherwise, it is allowed
			to write data to the file
		allow_dup : bool
			if True, it is allowed to open a GDS file with read-only mode
			when it has been opened in the same session

		Returns
		-------
		None

		See Also
		--------
		close: close a SeqArray GDS file

		Examples
		--------
		>>> f = ps.SeqVarGDSFile()
		>>> f.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.close()
		"""
		pycorearray.gdsfile.open(self, filename, readonly, allow_dup)
		try:
			# FileFormat and FileVersion, it does not raise an error if
			#   the attributes do not exist
			at = self.root().getattr()
			if at is None: at = {}
			fmt = at.get('FileFormat')
			if fmt is not None and fmt != 'SEQ_ARRAY':
				if fmt == 'SNP_ARRAY':
					raise ValueError("'%s' is a SNP GDS file, not a SeqArray "
						"GDS file." % filename)
				raise ValueError("'%s' is not a SeqArray GDS file "
					"('FileFormat' should be 'SEQ_ARRAY')." % filename)
			ver = at.get('FileVersion')
			if ver is not None and ver != 'v1.0':
				raise ValueError("Invalid FileVersion '%s' (should be v1.0)."
					% ver)
			if self.index('description', silent=True) is None:
				raise ValueError("'%s' is not a SeqArray GDS file." %
					filename)
			cc.SEQ_File_Init(self.fileid)
		except:
			pycorearray.gdsfile.close(self)
			raise

	def close(self):
		"""Close a SeqArray GDS file

		Returns
		-------
		None

		See Also
		--------
		open : open an existing SeqArray GDS file
		"""
		if self.fileid >= 0:
			cc.SEQ_File_Done(self.fileid)
		pycorearray.gdsfile.close(self)


	# ---- internal functions

	def _dim(self):
		# ploidy (-1 if no genotype), # of samples and # of variants
		return cc.SEQ_Summary(self.fileid, 'genotype')[0].tolist()

	def _seldim(self):
		# ploidy, # of selected samples and # of selected variants
		return cc.SEQ_Summary(self.fileid, 'genotype')[1].tolist()

	def _ploidy(self):
		p = self._dim()[0] if self._has_geno() else 2
		return p if p > 0 else 2

	def _has_geno(self):
		return self.index('genotype/data', silent=True) is not None

	def _has_dosage(self, name='annotation/format/DS'):
		if self.index(name + '/data', silent=True) is None:
			raise ValueError("No 'genotype/data' or '%s/data'." % name)
		return name

	def _apply(self, var_name, fun, *args, as_is='none', var_index='none',
			progress=False, copy=False, aslist=False):
		# apply a function over variants, the arrays passed to fun are not
		#   copied by default
		param = { 'useraw': None, 'progress': progress, 'copy': copy,
			'aslist': aslist }
		return cc.SEQ_Apply_Variant(self.fileid, var_name, fun, as_is,
			var_index, param, args if args else None)

	def _run(self, parallel, fun, *args, combine='concat',
			selection_flag=False):
		# run an internal function with or without multiple processes
		if parallel is None or parallel <= 1 or self._seldim()[2] <= 0:
			if selection_flag:
				return fun(self, None, *args)
			else:
				return fun(self, *args)
		return self.parallel(fun, *args, ncpu=parallel, combine=combine,
			selection_flag=selection_flag)


	# ---- filter

	def filter_push(self, reset=False):
		"""Push the filter to a stack

		Push the current filter of samples and variants to a stack, and it
		can be restored by `filter_pop()`.

		Parameters
		----------
		reset : bool
			if True, all samples and variants are selected after pushing;
			otherwise, the current filter is kept

		Returns
		-------
		None

		See Also
		--------
		filter_pop : restore the last filter in the stack

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 10))
		>>> f.filter_push()
		>>> f.set_filter(variant_sel=[0, 1], action='intersect')
		>>> f.get_data('variant.id')
		array([1, 2], dtype=int32)
		>>> f.filter_pop()
		>>> len(f.get_data('variant.id'))
		10
		>>> f.close()
		"""
		if reset:
			cc.SEQ_FilterPushEmpty(self.fileid)
		else:
			cc.SEQ_FilterPushLast(self.fileid)

	def filter_pop(self):
		"""Restore the last filter in the stack

		Returns
		-------
		None

		See Also
		--------
		filter_push : push the current filter to a stack
		"""
		cc.SEQ_FilterPop(self.fileid)

	def set_filter(self, sample_id=None, variant_id=None, sample_sel=None,
			variant_sel=None, action='set', ret_idx=False, warn=True,
			verbose=False):
		"""Set a filter of samples and variants

		Set a filter to select a subset of samples and/or variants. Without
		any of `sample_id`, `variant_id`, `sample_sel` and `variant_sel`,
		all samples and variants are selected.

		Parameters
		----------
		sample_id : array_like
			the IDs of the selected samples (see 'sample.id')
		variant_id : array_like
			the IDs of the selected variants (see 'variant.id')
		sample_sel : array_like or slice
			an array of bool for all samples in the file, or the indices of
			the selected samples starting from 0; ignored if `sample_id` is
			given
		variant_sel : array_like or slice
			an array of bool for all variants in the file, or the indices of
			the selected variants starting from 0; ignored if `variant_id`
			is given
		action : {'set', 'intersect', 'push', 'push+set', 'push+intersect',
				'pop'}
			'set' - set the filter; 'intersect' - set the filter within the
			current filter, then `sample_sel` and `variant_sel` are relative
			to the selected samples and variants; 'push' - push the current
			filter to a stack; 'push+set' and 'push+intersect' - push the
			current filter and then set the filter; 'pop' - restore the last
			filter in the stack
		ret_idx : bool
			if True, return the indices of the input in the selected samples
			and variants
		warn : bool
			if True, a warning is given when the indices are not strictly
			increasing, since the data are always returned in the order of
			the file
		verbose : bool
			if True, show the numbers of selected samples and variants

		Returns
		-------
		None, or a dict of 'sample_idx' and 'variant_idx' if `ret_idx` is
		True: `x[idx]` gives the data in the order of the input, where x is
		the data returned by `get_data()`; an index is -1 if an ID is not
		found, and it is None if no selection is given

		See Also
		--------
		reset_filter : select all samples and/or variants
		set_filter_chrom : select variants by chromosomes and positions
		set_filter_pos : select variants by positions and alleles
		set_filter_annot_id : select variants by 'annotation/id'
		set_filter_cond : select variants by MAF, MAC and missing rates
		get_filter : get the filter

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(sample_id=['HG00097', 'HG00096'], variant_id=[3, 4])
		>>> f.get_data('sample.id')
		array(['HG00096', 'HG00097'], dtype=object)
		>>> f.get_data('genotype')
		array([[[0, 0],
		        [0, 0]],
		<BLANKLINE>
		       [[0, 0],
		        [0, 0]]], dtype=int8)

		Select the samples and variants by indices:

		>>> f.set_filter(sample_sel=[0, 2], variant_sel=slice(10, 13))
		>>> f.get_data('$variant_index')
		array([10, 11, 12], dtype=int32)

		Select all samples and variants:

		>>> f.set_filter()
		>>> f.close()
		"""
		if action not in ('set', 'intersect', 'push', 'push+set',
				'push+intersect', 'pop'):
			raise ValueError("Invalid 'action'.")
		no_arg = (sample_id is None and variant_id is None and
			sample_sel is None and variant_sel is None)
		id = self.fileid

		if action in ('push', 'pop'):
			if not no_arg:
				raise ValueError("'sample_id', 'variant_id', 'sample_sel' "
					"and 'variant_sel' should be None.")
			if action == 'push':
				cc.SEQ_FilterPushLast(id)
			else:
				cc.SEQ_FilterPop(id)
			return None
		if action in ('push+set', 'push+intersect'):
			cc.SEQ_FilterPushLast(id)
		intersect = action in ('intersect', 'push+intersect')
		dm = self._seldim() if intersect else self._dim()

		# set sample filter
		ii_samp = None
		if sample_id is not None:
			sample_id = _as_id_array(sample_id, 'sample_id')
			cc.SEQ_SetSpaceSample(id, sample_id, intersect, verbose)
			if ret_idx:
				ii_samp = _match(sample_id, self.get_data('sample.id'))
		elif sample_sel is not None:
			sample_sel = _as_selection(sample_sel, dm[1], 'sample_sel')
			cc.SEQ_SetSpaceSample2(id, sample_sel, intersect, warn, verbose)
			if ret_idx:
				ii_samp = _sorted_index(sample_sel)

		# set variant filter
		ii_var = None
		if variant_id is not None:
			variant_id = _as_id_array(variant_id, 'variant_id')
			cc.SEQ_SetSpaceVariant(id, variant_id, intersect, verbose)
			if ret_idx:
				ii_var = _match(variant_id, self.get_data('variant.id'))
		elif variant_sel is not None:
			variant_sel = _as_selection(variant_sel, dm[2], 'variant_sel')
			cc.SEQ_SetSpaceVariant2(id, variant_sel, intersect, warn,
				verbose)
			if ret_idx:
				ii_var = _sorted_index(variant_sel)
		elif no_arg:
			cc.SEQ_SetSpaceSample(id, None, intersect, verbose)
			cc.SEQ_SetSpaceVariant(id, None, intersect, verbose)

		if ret_idx:
			return { 'sample_idx': ii_samp, 'variant_idx': ii_var }
		return None

	def reset_filter(self, sample=True, variant=True, verbose=False):
		"""Reset the filter

		Select all samples and/or all variants.

		Parameters
		----------
		sample : bool
			if True, all samples are selected
		variant : bool
			if True, all variants are selected
		verbose : bool
			if True, show the numbers of selected samples and variants

		Returns
		-------
		None

		See Also
		--------
		set_filter : set a filter of samples and variants
		"""
		if sample:
			cc.SEQ_SetSpaceSample(self.fileid, None, False, verbose)
		if variant:
			cc.SEQ_SetSpaceVariant(self.fileid, None, False, verbose)

	def set_filter_chrom(self, include=None, is_num=None, from_bp=None,
			to_bp=None, intersect=False, verbose=False):
		"""Set a filter of variants by chromosomes

		Select the variants on the chromosomes, or in the regions of
		chromosomes.

		Parameters
		----------
		include : array_like
			the chromosome codes, e.g., '22' or ['1', 'X']; None for all
			chromosomes
		is_num : bool
			if True, only the numeric chromosome codes are selected; if
			False, only the non-numeric codes; None for no restriction
		from_bp : array_like
			the lower bounds of positions (inclusive) with the same length
			as `include`, -1 or None for no bound; `from_bp` and `to_bp`
			should be both given or both None
		to_bp : array_like
			the upper bounds of positions (inclusive) with the same length
			as `include`, -1 or None for no bound
		intersect : bool
			if True, set the filter within the current filter
		verbose : bool
			if True, show the number of selected variants

		Returns
		-------
		None

		See Also
		--------
		set_filter : set a filter of samples and variants
		set_filter_pos : select variants by positions and alleles

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter_chrom('22', from_bp=16000000, to_bp=17000000)
		>>> f.summary('chromosome')
		{'22': 103}
		>>> f.close()
		"""
		def bp(x, name, n):
			if x is None: return None
			a = np.asarray(x, dtype=object).reshape(-1)
			v = [ -1 if (k is None or k != k) else int(k) for k in a ]
			if len(v) != n:
				raise ValueError("'%s' should have the same length as "
					"'include'." % name)
			return np.array(v, dtype=np.int32)

		if include is not None:
			include = _as_str_array(include, 'include')
			if any(s is None for s in include):
				raise ValueError("'include' should not have None.")
			if (from_bp is None) != (to_bp is None):
				if from_bp is None:
					from_bp = [ None ] * len(include)
				else:
					to_bp = [ None ] * len(include)
			from_bp = bp(from_bp, 'from_bp', len(include))
			to_bp = bp(to_bp, 'to_bp', len(include))
		elif from_bp is not None or to_bp is not None:
			raise ValueError("'from_bp' and 'to_bp' should be None.")
		cc.SEQ_SetSpaceChrom(self.fileid, include, is_num, from_bp, to_bp,
			bool(intersect), verbose)

	def set_filter_pos(self, chrom, pos, ref=None, alt=None, intersect=False,
			multi_pos=True, ret_idx=False, verbose=False):
		"""Set a filter of variants by positions

		Select the variants at the positions of chromosomes, and matching
		the reference and alternative alleles if they are given.

		Parameters
		----------
		chrom : str or array_like
			a chromosome code for all positions, or the chromosome codes
			with the same length as `pos`
		pos : array_like
			the positions
		ref : array_like
			the reference alleles with the same length as `pos`, None in the
			array matches any allele; `ref` and `alt` should be both given
			or both None
		alt : array_like
			the alternative alleles with the same length as `pos`, None in
			the array matches any allele
		intersect : bool
			if True, set the filter within the current filter
		multi_pos : bool
			if True, all variants at a position are selected (e.g.,
			multi-allelic sites stored in several variants); otherwise only
			the first matching variant
		ret_idx : bool
			if True, return the indices of the input in the selected
			variants
		verbose : bool
			if True, show the number of selected variants

		Returns
		-------
		None, or an array of int32 if `ret_idx` is True: the index of each
		input position in the selected variants, -1 if it is not found

		See Also
		--------
		set_filter : set a filter of samples and variants
		set_filter_chrom : select variants by chromosomes

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter_pos('22', [16059752, 16051497, 12345], ret_idx=True)
		array([ 1,  0, -1], dtype=int32)
		>>> f.get_data('$chrom_pos_allele')
		array(['22:16051497_A_G', '22:16059752_G_A'], dtype=object)
		>>> f.set_filter_pos('22', [16051497, 16059752], ['A', 'G'],
		...     ['G', 'T'])
		>>> f.get_data('$chrom_pos_allele')
		array(['22:16051497_A_G'], dtype=object)
		>>> f.close()
		"""
		pos = np.ascontiguousarray(np.asarray(pos).reshape(-1),
			dtype=np.int32)
		n = len(pos)
		if isinstance(chrom, (str, int, np.integer)):
			chrom = [ chrom ]
		chrom = _as_str_array(chrom, 'chrom')
		if len(chrom) != 1 and len(chrom) != n:
			raise ValueError("'chrom' should be a str or have the same "
				"length as 'pos'.")
		if (ref is None) != (alt is None):
			raise ValueError("'ref' and 'alt' should be both given.")
		if ref is not None:
			ref = _as_str_array(ref, 'ref')
			alt = _as_str_array(alt, 'alt')
			if len(ref) != n or len(alt) != n:
				raise ValueError("'ref' and 'alt' should have the same "
					"length as 'pos'.")
		id = self.fileid

		# no positions to match, set an empty variant filter
		if n == 0:
			cc.SEQ_SetSpaceVariant2(id, np.empty(0, dtype=np.int32), False,
				False, verbose)
			return np.empty(0, dtype=np.int32) if ret_idx else None

		# the unique chromosome codes in the order of appearance
		chr_lst = list(dict.fromkeys(chrom.tolist()))
		i0 = []; i1 = []; i2 = []
		# for-loop each chromosome, the indices start from 1 in the C code
		for chr1 in chr_lst:
			push = False
			if len(chrom) == 1 or len(chr_lst) == 1:
				# all the positions are on the chromosome, no order index
				#   is needed if they are in ascending order
				if np.all(pos[:-1] <= pos[1:]):
					i_sub = None
				else:
					i_sub = np.argsort(pos, kind='stable').astype(np.int32) + 1
			else:
				# None never matches any variant, but the indices are kept
				ii = np.flatnonzero(chrom == chr1)
				ii = ii[np.argsort(pos[ii], kind='stable')]
				i_sub = (ii + 1).astype(np.int32)
				# the next chromosome needs the current filter
				push = bool(intersect)
			if push:
				cc.SEQ_FilterPushLast(id)
			try:
				# set filter on chromosome first
				if i_sub is None:
					rg = (pos[0], pos[-1])
				else:
					rg = (pos[i_sub[0] - 1], pos[i_sub[-1] - 1])
				if chr1 is None:
					cc.SEQ_SetSpaceVariant2(id, np.empty(0, dtype=np.int32),
						False, False, False)
				else:
					cc.SEQ_SetSpaceChrom(id, np.array([chr1], dtype=object),
						None, np.array([rg[0]], dtype=np.int32),
						np.array([rg[1]], dtype=np.int32), bool(intersect),
						False)
				# the positions and indices of variants in the GDS file
				p1 = cc.SEQ_GetData(id, 'position', None, True, False)
				v1 = cc.SEQ_GetData(id, '$variant_index', None, True, False)
				v1 += 1
				if np.all(p1[:-1] <= p1[1:]):
					ord1 = None
				else:
					ord1 = np.argsort(p1, kind='stable').astype(np.int32) + 1
				v = cc.SEQ_FindMatchIndex(pos, ref, alt, i_sub, p1, v1, ord1,
					id, bool(multi_pos))
			finally:
				if push:
					cc.SEQ_FilterPop(id)
			i0.append(v[0]); i1.append(v[1]); i2.append(v[2])

		no_i0 = i0[0] is None
		i1 = np.concatenate(i1)
		i2 = np.concatenate(i2)

		# set the filter (-1 in the indices is a missing value)
		cc.SEQ_SetSpaceVariant2(id, i2 if multi_pos else i1, False, False,
			verbose)
		# output
		if ret_idx:
			if not no_i0:
				ii = np.empty(n, dtype=np.int32)
				ii[np.concatenate(i0) - 1] = i1
				i1 = ii
			v1 = cc.SEQ_GetData(id, '$variant_index', None, True, False)
			return _match(i1 - 1, v1)
		return None

	def set_filter_annot_id(self, annot_id, ret_idx=False, verbose=False):
		"""Set a filter of variants by the IDs in 'annotation/id'

		Parameters
		----------
		annot_id : array_like
			the IDs of the variants, e.g., RS IDs; '', '.' and None are
			not matched
		ret_idx : bool
			if True, return the indices of the IDs in the selected variants
		verbose : bool
			if True, show the number of selected variants

		Returns
		-------
		None, or an array of int32 if `ret_idx` is True: the index of each
		ID in the selected variants, -1 if it is not found

		See Also
		--------
		set_filter : set a filter of samples and variants

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter_annot_id(['rs139717388', 'rs141578542', 'xx'],
		...     ret_idx=True)
		array([ 1,  0, -1], dtype=int32)
		>>> f.get_data('annotation/id')
		array(['rs141578542', 'rs139717388'], dtype=object)
		>>> f.close()
		"""
		if isinstance(annot_id, str):
			annot_id = [ annot_id ]
		annot_id = _as_str_array(annot_id, 'annot_id')
		rv = cc.SEQ_SetSpaceAnnotID(self.fileid, annot_id, bool(ret_idx),
			bool(verbose))
		return rv if ret_idx else None

	def set_filter_cond(self, maf=None, mac=1, missing_rate=None,
			parallel=None, verbose=False):
		"""Set a filter of variants by MAF, MAC and missing rates

		Select the variants within the current filter according to the
		minor allele frequencies, the minor allele counts and the missing
		rates, which are calculated from the selected samples.

		Parameters
		----------
		maf : float or (float, float)
			a threshold `maf <= MAF`, or `maf[0] <= MAF < maf[1]`; None for
			no filter
		mac : int or (int, int)
			a threshold `mac <= MAC`, or `mac[0] <= MAC < mac[1]`; None for
			no filter
		missing_rate : float
			a threshold `missing rate <= missing_rate`; None for no filter
		parallel : int
			the number of processes, see `parallel()`
		verbose : bool
			if True, show the number of selected variants

		Returns
		-------
		None

		See Also
		--------
		set_filter : set a filter of samples and variants
		af_ac_missing : allele frequencies, allele counts and missing rates

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter_cond(maf=0.05, missing_rate=0.1)
		>>> f.summary()['num_variant_sel']
		3946
		>>> f.close()
		"""
		if _pair(maf) == (None, None) and _pair(mac) == (None, None) and \
				_pair(missing_rate) == (None, None):
			if verbose:
				print('No action in the filter of MAF, MAC and missing rate.')
			return None
		v = self.af_ac_missing(minor=True, parallel=parallel)
		sel = _select_cond(v, maf, mac, missing_rate)
		cc.SEQ_SetSpaceVariant2(self.fileid, sel, True, False, bool(verbose))
		return None

	def get_filter(self):
		"""Get the filter of samples and variants

		Returns
		-------
		SeqFilter : (sample_sel, variant_sel) - an array of bool for all
		samples in the file, and an array of bool for all variants

		See Also
		--------
		set_filter : set a filter of samples and variants

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=[1, 3])
		>>> v = f.get_filter()
		>>> v.variant_sel[:5]
		array([False,  True, False,  True, False])
		>>> f.set_filter(sample_sel=v.sample_sel, variant_sel=v.variant_sel)
		>>> f.close()
		"""
		v = cc.SEQ_GetSpace(self.fileid, False)
		return SeqFilter(v[0], v[1])


	# ---- data

	def get_data(self, var_name, pad_na=True, to_list=False):
		"""Get data

		Get the data of the selected samples and variants.

		Parameters
		----------
		var_name : str or list of str
			the variable name(s), see the notes
		pad_na : bool
			only for 'annotation/info/' and 'annotation/format/': if True
			and there is at most one value for each variant, a missing value
			is filled for the variants without a value, and an array is
			returned instead of `VarData`
		to_list : bool
			if True, variable-length data are returned as a list of arrays
			for the variants, instead of `VarData`

		Returns
		-------
		ndarray, tuple, list, scipy.sparse.csr_matrix or VarData; a dict
		of the variable names if `var_name` is a list

		Notes
		-----
		The variable names:

		- 'sample.id', 'variant.id', 'position', 'chromosome', 'allele'
		- 'genotype': an array of (variant, sample, ploidy), 0 is the
		  reference allele, 1 is the first alternative allele, and -1 is a
		  missing value; int8 if possible, otherwise int32
		- 'phase': an array of (variant, sample), 1 for phased genotypes
		- 'annotation/id', 'annotation/qual', 'annotation/filter'
		- 'annotation/info/VARIABLE', 'annotation/format/VARIABLE'
		- 'sample.annotation/VARIABLE'
		- '@genotype', 'annotation/info/@VARIABLE',
		  'annotation/format/@VARIABLE': the number of values for each
		  variant
		- '$dosage': the dosages of the reference allele, an array of
		  (variant, sample), -1 is a missing value
		- '$dosage_alt': the dosages of the alternative alleles; and
		  '$dosage_alt2' allows a partially missing genotype
		- '$dosage_sp', '$dosage_sp2': the sparse matrix (scipy.sparse) of
		  '$dosage_alt' and '$dosage_alt2', NaN is a missing value
		- '$num_allele': the number of distinct alleles for each variant
		- '$ref', '$alt': the reference and alternative alleles
		- '$chrom_pos': 'chromosome:position'; '$chrom_pos2' appends '_1',
		  '_2', ... to the duplicates; and '$chrom_pos_allele' is
		  'chromosome:position_ref_alt'
		- '$chromosome': the run-length encoding of chromosome, a tuple of
		  (values, lengths)
		- '$variant_index', '$sample_index': the indices of the selected
		  variants and samples in the file, starting from 0

		The data type of an array is the type stored in the file, except
		that variable-length integers are int32; a value of a factor in R is
		a str. A missing value is -1 in genotypes and dosages, the minimum
		(-2147483648) in the other int32 data, NaN in the floating-point
		data, and '' or None in the string data.

		See Also
		--------
		set_filter : set a filter of samples and variants
		apply : apply a function over variants
		block_apply : apply a function over the blocks of variants

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 3), sample_sel=slice(0, 4))
		>>> f.get_data('position')
		array([16051497, 16059752, 16060301], dtype=int32)
		>>> f.get_data('$dosage')
		array([[2, 1, 1, 1],
		       [2, 1, 1, 2],
		       [2, 2, 2, 2]], dtype=int8)
		>>> v = f.get_data(['allele', '$num_allele'])
		>>> v['allele']
		array(['A,G', 'G,A', 'G,T'], dtype=object)
		>>> f.close()
		"""
		vn = _var_names(var_name)
		rv = cc.SEQ_GetData(self.fileid, vn, None, bool(pad_na),
			bool(to_list))
		if isinstance(vn, str):
			return rv
		else:
			return dict(zip(vn, rv))

	def apply(self, var_name, fun, *args, as_is='none', var_index='none',
			progress=False, copy=True):
		"""Apply a function over variants

		Call a function with the data of each selected variant.

		Parameters
		----------
		var_name : str or list of str
			the variable name(s): 'variant.id', 'position', 'chromosome',
			'allele', 'genotype', 'phase', 'annotation/id',
			'annotation/qual', 'annotation/filter',
			'annotation/info/VARIABLE', 'annotation/format/VARIABLE',
			'$dosage', '$dosage_alt', '$dosage_alt2', '$num_allele', '$ref',
			'$alt', '$chrom_pos', '$chrom_pos_allele' and '$variant_index'
		fun : callable
			`fun(x, *args)`, or `fun(index, x, *args)` if `var_index` is
			not 'none'; x is the data of a variant, or a dict of the
			variable names if `var_name` is a list. The genotypes of a
			variant are an array of (sample, ploidy), and the dosages are
			an array of (sample,)
		*args
			the additional arguments passed to `fun`
		as_is : {'none', 'list', 'int32', 'float64', 'str', 'bool', 'int8'}
			the returned value: 'none' - nothing; 'list' - a list of the
			values returned from `fun`; otherwise an array of the type
		var_index : {'none', 'relative', 'absolute'}
			'relative' - the index in the selected variants is passed to
			`fun`; 'absolute' - the index of the variant in the file; the
			index starts from 0
		progress : bool
			if True, show the progress information
		copy : bool
			the buffer of a variable is reused for the next variant, so a
			copy is passed to `fun` by default; if False, no copy is made,
			and `fun` should not keep or return a reference to x

		Returns
		-------
		None, a list or an ndarray according to `as_is`

		See Also
		--------
		block_apply : apply a function over the blocks of variants
		get_data : get data

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 4))
		>>> f.apply('genotype', lambda x: np.mean(x == 0), as_is='float64')
		array([0.69505495, 0.94322344, 0.99954212, 0.99954212])
		>>> f.apply(['position', '$num_allele'],
		...     lambda i, x: (i, int(x['position'][0]), int(x['$num_allele'][0])),
		...     as_is='list', var_index='absolute')
		[(0, 16051497, 2), (1, 16059752, 2), (2, 16060301, 2), (3, 16060451, 2)]
		>>> f.close()
		"""
		if as_is not in _AS_IS:
			raise ValueError("Invalid 'as_is'.")
		if var_index not in _VAR_INDEX:
			raise ValueError("Invalid 'var_index'.")
		rv = self._apply(_var_names(var_name), fun, *args,
			as_is=_AS_IS[as_is], var_index=var_index,
			progress=bool(progress), copy=bool(copy))
		return None if as_is == 'none' else rv

	def block_apply(self, var_name, fun, *args, as_is='none',
			var_index='none', bsize=1024, pad_na=True, to_list=False,
			progress=False):
		"""Apply a function over the blocks of variants

		Call a function with the data of each block of the selected
		variants, where the data are the same as `get_data()` with the
		variants of the block.

		Parameters
		----------
		var_name : str or list of str
			the variable name(s), see `get_data()`
		fun : callable
			`fun(x, *args)`, or `fun(index, x, *args)` if `var_index` is
			not 'none'; x is the data of a block, or a dict of the variable
			names if `var_name` is a list
		*args
			the additional arguments passed to `fun`
		as_is : {'none', 'list', 'concat'}
			the returned value: 'none' - nothing; 'list' - a list of the
			values returned from `fun`; 'concat' - the values returned from
			`fun` are concatenated by numpy.concatenate()
		var_index : {'none', 'relative', 'absolute'}
			'relative' - the index of the first variant of the block in the
			selected variants is passed to `fun`; 'absolute' - the index
			of the first variant in the file; the index starts from 0
		bsize : int
			the number of variants in a block
		pad_na : bool
			see `get_data()`
		to_list : bool
			see `get_data()`
		progress : bool
			if True, show the progress information

		Returns
		-------
		None, a list or an ndarray according to `as_is`

		See Also
		--------
		apply : apply a function over variants
		get_data : get data

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 2500))
		>>> f.block_apply('$dosage', lambda x: x.shape, as_is='list')
		[(1024, 1092), (1024, 1092), (452, 1092)]
		>>> v = f.block_apply('$dosage',
		...     lambda x: np.mean(x == 0, axis=1), as_is='concat')
		>>> v.shape
		(2500,)
		>>> f.close()
		"""
		if as_is not in ('none', 'list', 'concat'):
			raise ValueError("Invalid 'as_is'.")
		if var_index not in _VAR_INDEX:
			raise ValueError("Invalid 'var_index'.")
		param = { 'bsize': int(bsize), 'useraw': None,
			'padNA': bool(pad_na), 'tolist': bool(to_list),
			'progress': bool(progress) }
		rv = cc.SEQ_BApply_Variant(self.fileid, _var_names(var_name), fun,
			'none' if as_is == 'none' else 'list', var_index, param,
			args if args else None)
		if as_is == 'none':
			return None
		elif as_is == 'concat':
			return _combine(rv, 'concat')
		return rv

	def parallel(self, fun, *args, ncpu=None, split='by_variant',
			combine=None, selection_flag=False, mp_context=None):
		"""Apply a function in parallel

		Call a function in multiple processes: the file is opened in each
		process with the current filter, and the selected variants (or
		samples) are split into `ncpu` non-overlapping parts.

		Parameters
		----------
		fun : callable
			`fun(f, *args)`, or `fun(f, selflag, *args)` if `selection_flag`
			is True; f is the SeqVarGDSFile object opened in the process.
			`fun`, `args` and the returned value should be picklable, e.g.,
			`fun` is defined at the top level of a module
		*args
			the additional arguments passed to `fun`
		ncpu : int
			the number of processes; if None or 1, `fun(self, *args)` is
			called in the current process
		split : {'by_variant', 'by_sample', 'none'}
			'by_variant' - split the selected variants; 'by_sample' - split
			the selected samples; 'none' - no splitting, each process works
			with the same filter
		combine : {None, 'list', 'concat', 'none'} or callable
			None or 'list' - a list of the values returned from the
			processes; 'concat' - the values are concatenated; 'none' -
			nothing is returned; a function - `combine(v1, v2)` is called
			to combine the values successively
		selection_flag : bool
			if True, an array of bool is passed to `fun`: it has a value for
			each selected variant (or sample) of the current filter, and
			True if the variant (or sample) is in the process
		mp_context : str or multiprocessing context
			how to start a process, see multiprocessing.get_context();
			None for the default of the platform

		Returns
		-------
		the value(s) returned from `fun` according to `combine`

		See Also
		--------
		apply : apply a function over variants

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> v = f.parallel(ps.SeqVarGDSFile.num_allele, ncpu=2,
		...     combine='concat')
		>>> len(v)
		19773
		>>> f.close()
		"""
		if split not in ('by_variant', 'by_sample', 'none'):
			raise ValueError("Invalid 'split'.")
		if ncpu is None or ncpu <= 1:
			if selection_flag:
				flag = None
				if split != 'none':
					n = self._seldim()[2 if split == 'by_variant' else 1]
					flag = np.ones(n, dtype=np.bool_)
				rv = fun(self, flag, *args)
			else:
				rv = fun(self, *args)
			return _combine([ rv ], combine)

		import concurrent.futures
		import multiprocessing
		if mp_context is None or isinstance(mp_context, str):
			mp_context = multiprocessing.get_context(mp_context)
		# the current filter, None if all are selected
		dm = self._dim(); sdm = self._seldim()
		flt = self.get_filter()
		ssel = None if sdm[1] == dm[1] else np.packbits(flt.sample_sel)
		vsel = None if sdm[2] == dm[2] else np.packbits(flt.variant_sel)
		split = { 'by_variant': 'by.variant', 'by_sample': 'by.sample',
			'none': 'none' }[split]
		ncpu = int(ncpu)
		with concurrent.futures.ProcessPoolExecutor(max_workers=ncpu,
				mp_context=mp_context) as pool:
			jobs = [ pool.submit(_parallel_worker, self.filename, ssel, vsel,
				split, i, ncpu, bool(selection_flag), fun, args)
				for i in range(ncpu) ]
			rv = [ j.result() for j in jobs ]
		return _combine(rv, combine)


	# ---- summary

	def summary(self, var_name=None):
		"""Summary of a SeqArray file

		Parameters
		----------
		var_name : str
			None for the file; 'genotype' for the dimensions of genotypes;
			'chromosome' for the numbers of selected variants on the
			chromosomes; or a path of GDS node for the total number of
			elements

		Returns
		-------
		dict or int

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(sample_sel=slice(0, 10))
		>>> v = f.summary()
		>>> (v['ploidy'], v['num_sample'], v['num_variant'])
		(2, 1092, 19773)
		>>> (v['num_sample_sel'], v['num_variant_sel'])
		(10, 19773)
		>>> f.summary('genotype')
		{'dim': (19773, 1092, 2), 'seldim': (19773, 10, 2)}
		>>> f.summary('chromosome')
		{'22': 19773}
		>>> f.close()
		"""
		if var_name is None:
			dm = self._dim(); sdm = self._seldim()
			at = self.root().getattr()
			if at is None: at = {}
			rv = { 'filename': self.filename,
				'version': at.get('FileVersion'),
				'ploidy': dm[0] if dm[0] >= 0 else None,
				'num_sample': dm[1], 'num_variant': dm[2],
				'num_sample_sel': sdm[1], 'num_variant_sel': sdm[2] }
			for nm, path in (('info', 'annotation/info'),
					('format', 'annotation/format'),
					('sample_annot', 'sample.annotation')):
				n = self.index(path, silent=True)
				rv[nm] = [] if n is None else \
					[ s for s in n.ls() if not s.startswith('@') ]
			return rv
		elif var_name in ('genotype', 'phase'):
			v = cc.SEQ_Summary(self.fileid, var_name)
			return { 'dim': tuple(v[0].tolist()[::-1]),
				'seldim': tuple(v[1].tolist()[::-1]) }
		elif var_name == 'chromosome':
			v = cc.SEQ_SummaryChrom(self.fileid)
			return dict(zip(v[0].tolist(), v[1].tolist()))
		else:
			return cc.SEQ_Summary(self.fileid, var_name)


	# ---- data analysis

	def num_allele(self):
		"""The number of alleles

		Returns
		-------
		ndarray of int32 : the number of distinct alleles for each selected
		variant

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> np.unique(f.num_allele(), return_counts=True)
		(array([2], dtype=int32), array([19773]))
		>>> f.close()
		"""
		return self.get_data('$num_allele')

	def missing_rate(self, per_variant=True, parallel=None):
		"""Missing rates

		Calculate the missing rates of genotypes per variant or per sample
		with the selected samples and variants; the dosages in
		'annotation/format/DS' are used if there is no genotype.

		Parameters
		----------
		per_variant : bool
			if True, the missing rate for each selected variant; if False,
			the missing rate for each selected sample; None for both
		parallel : int
			the number of processes, see `parallel()`

		Returns
		-------
		ndarray of float64, or a dict of 'variant' and 'sample' if
		`per_variant` is None

		See Also
		--------
		allele_freq : allele frequencies
		af_ac_missing : allele frequencies, allele counts and missing rates

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.missing_rate()[:4]
		array([0., 0., 0., 0.])
		>>> f.missing_rate(per_variant=False).shape
		(1092,)
		>>> f.close()
		"""
		gv = self._has_geno()
		if not gv: self._has_dosage()
		sdm = self._seldim()
		denom = sdm[2] * (self._dim()[0] if gv else 1)
		if per_variant is None:
			rv = self._run(parallel, _fc_missing, None, combine=lambda a, b:
				(np.concatenate((a[0], b[0])), a[1] + b[1]))
			with np.errstate(divide='ignore', invalid='ignore'):
				return { 'variant': rv[0], 'sample': rv[1] / denom }
		elif per_variant:
			return self._run(parallel, _fc_missing, True)
		else:
			rv = self._run(parallel, _fc_missing, False,
				combine=lambda a, b: a + b)
			with np.errstate(divide='ignore', invalid='ignore'):
				return rv / denom

	def _af_ac(self, freq, ref_allele, minor, parallel):
		# allele frequencies or allele counts
		ref = ref_allele
		if ref is None or isinstance(ref, (int, np.integer)):
			if ref is not None:
				ref = int(ref)
				if ref < 0:
					raise ValueError("'ref_allele' should be >= 0.")
			return self._run(parallel, _fc_af_ac, freq, ref, bool(minor),
				selection_flag=True)
		ref = np.asarray(ref)
		if ref.ndim != 1 or len(ref) != self._seldim()[2]:
			raise ValueError("'ref_allele' should be an int, or an array "
				"with the length of the selected variants.")
		if ref.dtype.kind in 'iu':
			if len(ref) > 0 and ref.min() < 0:
				raise ValueError("'ref_allele' should be >= 0.")
			ref = ref.astype(np.int32)
		elif ref.dtype.kind in 'USO':
			ref = _as_str_array(ref, 'ref_allele')
		else:
			raise TypeError("'ref_allele' should be integers or str.")
		return self._run(parallel, _fc_af_ac, freq, ref, bool(minor),
			selection_flag=True)

	def allele_freq(self, ref_allele=0, minor=False, parallel=None):
		"""Allele frequencies

		Calculate the allele frequencies of the selected variants with the
		selected samples; the dosages in 'annotation/format/DS' are used if
		there is no genotype.

		Parameters
		----------
		ref_allele : int, array_like or None
			0 - the frequency of the reference allele; an int - the
			frequency of the allele with the index (1 for the first
			alternative allele); an array of int with the length of the
			selected variants - the index of allele for each variant; an
			array of str - the allele for each variant (e.g., ancestral
			alleles), None in the array for a missing value; None - the
			frequencies of all alleles
		minor : bool
			if True, return the minor allele frequency, i.e., min(p, 1-p)
		parallel : int
			the number of processes, see `parallel()`

		Returns
		-------
		ndarray of float64, NaN if all genotypes of a variant are missing or
		the allele is not found; or a list of arrays if `ref_allele` is None

		See Also
		--------
		allele_count : allele counts
		af_ac_missing : allele frequencies, allele counts and missing rates

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 4))
		>>> f.allele_freq()
		array([0.69505495, 0.94322344, 0.99954212, 0.99954212])
		>>> f.allele_freq(minor=True)
		array([0.30494505, 0.05677656, 0.00045788, 0.00045788])
		>>> f.allele_freq(None)[0]
		array([0.69505495, 0.30494505])
		>>> f.allele_freq(f.get_data('$alt'))
		array([0.30494505, 0.05677656, 0.00045788, 0.00045788])
		>>> f.close()
		"""
		return self._af_ac(True, ref_allele, minor, parallel)

	def allele_count(self, ref_allele=0, minor=False, parallel=None):
		"""Allele counts

		Calculate the allele counts of the selected variants with the
		selected samples; the dosages in 'annotation/format/DS' are used if
		there is no genotype.

		Parameters
		----------
		ref_allele : int, array_like or None
			0 - the count of the reference allele; an int - the count of
			the allele with the index (1 for the first alternative allele);
			an array of int with the length of the selected variants - the
			index of allele for each variant; an array of str - the allele
			for each variant, None in the array for a missing value; None -
			the counts of all alleles
		minor : bool
			if True, return the minor allele count
		parallel : int
			the number of processes, see `parallel()`

		Returns
		-------
		ndarray of int32, -1 if all genotypes of a variant are missing or
		the allele is not found (an array of float64 and NaN when it is
		calculated from the dosages); or a list of arrays if `ref_allele`
		is None

		See Also
		--------
		allele_freq : allele frequencies
		af_ac_missing : allele frequencies, allele counts and missing rates

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 4))
		>>> f.allele_count()
		array([1518, 2060, 2183, 2183], dtype=int32)
		>>> f.allele_count(1)
		array([666, 124,   1,   1], dtype=int32)
		>>> f.allele_count(None)[0]
		array([1518,  666], dtype=int32)
		>>> f.close()
		"""
		return self._af_ac(False, ref_allele, minor, parallel)

	def af_ac_missing(self, minor=False, alt=False, ns=False, parallel=None):
		"""Allele frequencies, allele counts and missing rates

		Calculate the allele frequencies, the allele counts and the missing
		rates of the selected variants in one pass with the selected
		samples; the dosages in 'annotation/format/DS' are used if there is
		no genotype.

		Parameters
		----------
		minor : bool
			if True, return the minor allele frequencies and counts
		alt : bool
			if True, return the frequencies and counts of the alternative
			allele(s), instead of the reference allele
		ns : bool
			if True, also return the number of samples with non-missing
			genotypes
		parallel : int
			the number of processes, see `parallel()`

		Returns
		-------
		dict of ndarray : 'af' - allele frequencies (float64, NaN for a
		missing value); 'ac' - allele counts (int32 and -1 for a missing
		value, or float64 and NaN when it is calculated from the dosages);
		'miss' - missing rates (float64); and 'ns' (int32) if `ns` is True

		See Also
		--------
		allele_freq : allele frequencies
		allele_count : allele counts
		missing_rate : missing rates

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> f.set_filter(variant_sel=slice(0, 4))
		>>> v = f.af_ac_missing(minor=True)
		>>> v['af']
		array([0.30494505, 0.05677656, 0.00045788, 0.00045788])
		>>> v['ac']
		array([666, 124,   1,   1], dtype=int32)
		>>> v['miss']
		array([0., 0., 0., 0.])
		>>> f.close()
		"""
		gv = self._has_geno()
		if not gv: self._has_dosage()
		m3 = self._run(parallel, _fc_af_ac_miss, bool(minor), bool(alt))
		ac = m3[:, 1].copy()
		if gv:
			ac[np.isnan(ac)] = -1
			ac = ac.astype(np.int32)
		rv = { 'af': m3[:, 0].copy(), 'ac': ac, 'miss': m3[:, 2].copy() }
		if ns:
			n = self._seldim()[1]
			rv['ns'] = np.round(n * (1 - rv['miss'])).astype(np.int32)
		return rv


	# ---- variant units

	def unit_sliding_windows(self, win_size=5000, win_shift=2500, win_start=0,
			dup_rm=True, verbose=False):
		"""Variant units via sliding windows

		Generate the units of the selected variants via sliding windows on
		each chromosome according to the positions.

		Parameters
		----------
		win_size : int
			the window size in base pairs
		win_shift : int
			the shift of the sliding window in base pairs
		win_start : int
			the start position of the first window in base pairs
		dup_rm : bool
			if True, remove the windows without any variant, and the windows
			with the same variants as the previous one
		verbose : bool
			if True, show the number of units

		Returns
		-------
		SeqUnitList : the columns of `desp` are 'chr', 'start' and 'end'
		(inclusive)

		See Also
		--------
		unit_filter_cond : filter the variants in the units
		unit_apply : apply a function to each unit

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> units = f.unit_sliding_windows(win_size=100000, win_shift=50000)
		>>> units
		<SeqUnitList: 702 units (chr, start, end)>
		>>> units.desp['start'][:3]
		array([16000000, 16050000, 16100000], dtype=int32)
		>>> units.index[0]
		array([0, 1, 2, 3, 4, 5], dtype=int32)
		>>> f.close()
		"""
		win_size = operator.index(win_size)
		win_shift = operator.index(win_shift)
		win_start = operator.index(win_start)
		for v, nm in ((win_size, 'win_size'), (win_shift, 'win_shift')):
			if v <= 0 or v > 2147483647:
				raise ValueError("'%s' should be a positive integer." % nm)
		if abs(win_start) > 2147483647:
			raise ValueError("'win_start' is out of range.")
		# the runs of chromosomes, and the runs could have the same chromosome
		val, length = self.get_data('$chromosome')
		runs = {}; st = 0
		for c, m in zip(val.tolist(), length.tolist()):
			runs.setdefault(c, []).append(slice(st, st + m))
			st += m
		pos = self.get_data('position')
		idx = self.get_data('$variant_index')
		desp = [ [], [], [] ]
		index = []
		for c, rg in runs.items():
			p = np.concatenate([ pos[s] for s in rg ])
			ii = np.concatenate([ idx[s] for s in rg ])
			if np.any(p[1:] < p[:-1]):
				o = np.argsort(p, kind='stable')
				p = p[o]; ii = ii[o]
			start, lst = cc.SEQ_Unit_SlidingWindows(p, ii, win_size, win_shift,
				win_start, bool(dup_rm))
			end = start.astype(np.int64) + (win_size - 1)
			if len(end) == 0 or end.max() <= 2147483647:
				end = end.astype(np.int32)
			desp[0].append(np.full(len(start), c, dtype=object))
			desp[1].append(start)
			desp[2].append(end)
			index.extend(lst)
			if verbose:
				print('Chromosome %s, # of units: %d' % (c, len(start)))
		if verbose:
			print('# of units in total: %d' % len(index))
		tp = (object, np.int32, np.int32)
		return SeqUnitList(index, { nm: np.concatenate(v) if v else
			np.empty(0, dtype=t)
			for nm, v, t in zip(('chr', 'start', 'end'), desp, tp) })

	def unit_filter_cond(self, units, maf=None, mac=1, missing_rate=None,
			min_size=1, parallel=None, verbose=False):
		"""Filter the variants in the units by MAF, MAC and missing rates

		Remove the variants from the units according to the minor allele
		frequencies, the minor allele counts and the missing rates, which are
		calculated from the selected samples. The current filter of variants
		is not used, and it is not changed.

		Parameters
		----------
		units : SeqUnitList
			the variant units
		maf : float or (float, float)
			a threshold `maf <= MAF`, or `maf[0] <= MAF < maf[1]`; None for
			no filter
		mac : int or (int, int)
			a threshold `mac <= MAC`, or `mac[0] <= MAC < mac[1]`; None for
			no filter
		missing_rate : float
			a threshold `missing rate <= missing_rate`; None for no filter
		min_size : int
			the minimum number of variants in a unit, the units with fewer
			variants are removed
		parallel : int
			the number of processes, see `parallel()`
		verbose : bool
			if True, show the numbers of excluded variants and units

		Returns
		-------
		SeqUnitList

		See Also
		--------
		set_filter_cond : set a filter of variants by MAF, MAC and missing rates
		unit_apply : apply a function to each unit

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> units = f.unit_sliding_windows(win_size=100000, win_shift=50000)
		>>> rare = f.unit_filter_cond(units, maf=(0, 0.01))
		>>> (units.summary()['num_variant'], rare.summary()['num_variant'])
		(19773, 12623)
		>>> f.close()
		"""
		_check_units(units)
		self._check_unit_index(units)
		id = self.fileid
		sel = np.zeros(self._dim()[2], dtype=np.bool_)
		for x in units.index: sel[x] = True
		n = np.count_nonzero(sel)
		if n > 0:
			cc.SEQ_FilterPushLast(id)
			try:
				cc.SEQ_SetSpaceVariant2(id, sel, False, False, False)
				v = self.af_ac_missing(minor=True, parallel=parallel)
			finally:
				cc.SEQ_FilterPop(id)
			sel[sel] = _select_cond(v, maf, mac, missing_rate)
		idx = [ x[sel[x]] for x in units.index ]
		rv = SeqUnitList(idx, units.desp)
		flag = np.array([ len(x) >= min_size for x in idx ], dtype=np.bool_)
		if not flag.all():
			rv = rv.subset(flag)
		if verbose:
			print('# of excluded variants: %d' % (n - np.count_nonzero(sel)))
			print('# of removed units: %d' % (len(units) - len(rv)))
		return rv

	def _check_unit_index(self, units):
		n = self._dim()[2]
		for i, x in enumerate(units.index):
			if len(x) > 0 and (x.max() >= n or x.min() < 0):
				raise IndexError('the variant indices of units.index[%d] are '
					'out of range.' % i)

	def unit_apply(self, units, var_name, fun, *args, as_is='none',
			parallel=None, bl_size=256, pad_na=True, to_list=False,
			progress=False, mp_context=None):
		"""Apply a function to each variant unit

		Call a function with the data of each unit, where the data are the same
		as `get_data()` with the selected samples and the variants in the unit.
		The current filter of variants is not used, and it is not changed.

		Parameters
		----------
		units : SeqUnitList
			the variant units
		var_name : str or list of str
			the variable name(s), see `get_data()`
		fun : callable
			`fun(x, *args)`; x is the data of a unit, or a dict of the variable
			names if `var_name` is a list. The variants in x are in the order
			of the file. With multiple processes, `fun` and `args` should be
			picklable, e.g., `fun` is defined at the top level of a module
		*args
			the additional arguments passed to `fun`
		as_is : {'none', 'list', 'concat'}
			the returned value: 'none' - nothing; 'list' - a list of the
			values returned from `fun`; 'concat' - the values (scalars or
			arrays) are concatenated to an array
		parallel : int
			the number of processes
		bl_size : int
			the number of units in a block for load balancing: a process works
			on the next block when it completes a block
		pad_na : bool
			see `get_data()`
		to_list : bool
			see `get_data()`
		progress : bool
			if True, show the progress information
		mp_context : str or multiprocessing context
			how to start a process, see `parallel()`

		Returns
		-------
		None, a list or an ndarray according to `as_is`

		See Also
		--------
		unit_sliding_windows : create units via sliding windows
		block_apply : apply a function over the blocks of variants

		Examples
		--------
		>>> f = ps.open(ps.example_path('1KG_phase1_release_v3_chr22.gds'))
		>>> units = f.unit_sliding_windows(win_size=100000, win_shift=50000)
		>>> f.unit_apply(units[:4], 'genotype', lambda x: x.shape[0],
		...     as_is='concat')
		array([6, 7, 3, 8])

		The number of alternative alleles in a window for each sample:

		>>> v = f.unit_apply(units[:50], '$dosage_alt', lambda x: x.sum(axis=0),
		...     as_is='list')
		>>> np.array(v).shape
		(50, 1092)
		>>> f.close()
		"""
		_check_units(units)
		if as_is not in ('none', 'list', 'concat'):
			raise ValueError("Invalid 'as_is'.")
		if bl_size < 1:
			raise ValueError("'bl_size' should be a positive integer.")
		self._check_unit_index(units)
		n = len(units)
		keep = as_is != 'none'
		param = (_var_names(var_name), bool(pad_na), bool(to_list), keep)
		prog = cc.SEQ_Progress(n) if progress else None

		if parallel is None or parallel <= 1 or n <= 1:
			cc.SEQ_ClearVarMap(self.fileid)
			cc.SEQ_FilterPushLast(self.fileid)
			try:
				rv = _unit_block(self, units.index, param, fun, args, prog)
			finally:
				cc.SEQ_FilterPop(self.fileid)
		else:
			import concurrent.futures
			import multiprocessing
			if mp_context is None or isinstance(mp_context, str):
				mp_context = multiprocessing.get_context(mp_context)
			# the blocks of units
			ncpu = int(parallel); bl_size = int(bl_size)
			if bl_size * ncpu > n:
				bl_size = max(n // ncpu, 1)
			blocks = [ units.index[i:i+bl_size] for i in range(0, n, bl_size) ]
			# the filter of samples, None if all samples are selected
			bits = None
			if self._seldim()[1] != self._dim()[1]:
				bits = np.packbits(self.get_filter().sample_sel)
			init = (self.filename, bits, param, pickle.dumps((fun, args)))
			rv = []
			with concurrent.futures.ProcessPoolExecutor(
					max_workers=min(ncpu, len(blocks)), mp_context=mp_context,
					initializer=_unit_init, initargs=init) as pool:
				jobs = [ pool.submit(_unit_worker, x) for x in blocks ]
				try:
					for j, x in zip(jobs, blocks):
						rv.extend(j.result())
						if prog is not None:
							cc.SEQ_ProgressAdd(prog, len(x))
				except BaseException:
					pool.shutdown(wait=False, cancel_futures=True)
					raise
		return _combine(rv, as_is)
