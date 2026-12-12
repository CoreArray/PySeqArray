# Shared helpers of the tests
#
# The reference values in tests/data/golden.gds are created by the R package
# SeqArray, see tools/make_golden.R

import os
import numpy as np
import pytest
import pycorearray
import pyseqarray as ps


DATA_DIR = os.path.join(os.path.dirname(__file__), 'data')

# the example files
FILES = {
	'kg': ps.example_path('1KG_phase1_release_v3_chr22.gds'),
	'ceu': ps.example_path('CEU_Exon.gds'),
	'ds': ps.example_path('Imputed_dosages.gds'),
	'small': os.path.join(DATA_DIR, 'small.gds'),
}

# NA of integer in R
NA_R = -2147483648


class Golden:
	"""The reference values from the R package SeqArray"""

	def __init__(self):
		self.file = pycorearray.gdsfile()
		self.file.open(os.path.join(DATA_DIR, 'golden.gds'))

	def close(self):
		self.file.close()

	def has(self, case, key):
		path = case + '/' + key.replace('/', '~')
		return self.file.index(path, silent=True) is not None

	def get(self, case, key):
		"""a reference value as it is in R"""
		path = case + '/' + key.replace('/', '~')
		return np.asarray(self.file.index(path).read())

	def get_str(self, case, key):
		"""a list of str, None for NA in R"""
		return [ None if s == '<NA>' else s
			for s in self.get(case, key).tolist() ]

	def get_index(self, case, key):
		"""indices starting from 0, -1 for NA in R"""
		v = self.get(case, key).astype(np.int64)
		return np.where(v == NA_R, -1, v - 1)

	def check(self, case, key, value, na=None):
		"""compare a value from pyseqarray with the reference value

		na: the missing value in pyseqarray for NA of integer in R
		"""
		__tracebackhide__ = True
		if isinstance(value, ps.VarData) or (isinstance(value, list) and
				not self.has(case, key)):
			# variable-length data, or a list of arrays
			if isinstance(value, list):
				length = np.array([ len(x) for x in value ])
				data = np.concatenate(value) if value else np.empty(0)
			else:
				length = value.length; data = value.data
			self.check(case, key + '@length', length)
			self.check(case, key + '@data', data, na=na)
			return
		gold = self.get(case, key)
		value = np.asarray(value)
		assert value.shape == gold.shape, \
			'%s/%s: shape %s != %s' % (case, key, value.shape, gold.shape)
		what = '%s/%s' % (case, key)
		if gold.dtype.kind in 'OUS':
			v = [ '<NA>' if s is None else s for s in value.ravel().tolist() ]
			assert v == gold.ravel().tolist(), what
		elif gold.dtype.kind == 'f':
			assert value.dtype.kind in 'fiu', what
			np.testing.assert_allclose(value.astype(np.float64), gold,
				rtol=1e-12, atol=0, equal_nan=True, err_msg=what)
		else:
			assert value.dtype.kind in 'iub', \
				'%s: dtype %s' % (what, value.dtype)
			g = gold.astype(np.int64)
			if na is not None:
				g = np.where(g == NA_R, na, g)
			np.testing.assert_array_equal(value.astype(np.int64), g,
				err_msg=what)


@pytest.fixture(scope='session')
def gold():
	g = Golden()
	yield g
	g.close()


@pytest.fixture
def open_file():
	"""open an example file, which is closed after the test"""
	files = []
	def _open(key):
		f = ps.open(FILES[key])
		files.append(f)
		return f
	yield _open
	for f in files:
		f.close()


def set_case_filter(f, gold, case):
	"""set the filter of a case in the reference values"""
	ssel = gold.get(case, 'sample_sel').astype(bool)
	vsel = gold.get(case, 'variant_sel').astype(bool)
	f.set_filter(sample_sel=ssel, variant_sel=vsel)
