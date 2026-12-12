# Tests of get_data(), compared with seqGetData() in R

import numpy as np
import pytest
import pyseqarray as ps
from conftest import FILES, set_case_filter


VARS_COMMON = ['sample.id', 'variant.id', 'position', 'chromosome', 'allele',
	'annotation/id', 'annotation/qual', 'annotation/filter', '$num_allele',
	'$ref', '$alt', '$chrom_pos', '$chrom_pos2', '$chrom_pos_allele']
VARS_GENO = ['genotype', '$dosage', '$dosage_alt', '$dosage_alt2']

VARS = {
	'kg': VARS_COMMON + ['sample.annotation/Population',
		'sample.annotation/Gender', 'phase', '@genotype'],
	'ceu': VARS_COMMON + [ 'annotation/info/' + s for s in
		('AA', 'AC', 'AN', 'DP', 'HM2', 'HM3', 'OR', 'GP', 'BN') ] +
		['annotation/info/@AA', 'annotation/format/DP',
		'sample.annotation/family', 'phase', '@genotype'],
	'ds': VARS_COMMON + ['annotation/format/DS'],
	'small': VARS_COMMON + [ 'annotation/info/' + s for s in
		('NS', 'DP', 'AF', 'AC', 'AA', 'DB', 'VT', 'MQ', 'CI') ] +
		['annotation/info/@VT'] + [ 'annotation/format/' + s for s in
		('DP', 'GQ', 'AD', 'HQ', 'FT') ] +
		['annotation/format/@AD', 'phase', '@genotype'],
}

CASES = ['kg_sub', 'ceu_all', 'ceu_sub', 'ds_all', 'ds_sub', 'small_all',
	'small_sub']


@pytest.mark.parametrize('case', CASES)
def test_get_data(gold, open_file, case):
	fk = case.split('_')[0]
	f = open_file(fk)
	set_case_filter(f, gold, case)
	n = 0
	for nm in VARS[fk]:
		if not (gold.has(case, nm) or gold.has(case, nm + '@length')):
			continue
		gold.check(case, nm, f.get_data(nm))
		n += 1
	assert n >= len(VARS_COMMON)
	# the indices start from 0 in Python
	for nm in ('$variant_index', '$sample_index'):
		v = f.get_data(nm)
		assert v.dtype == np.int32
		gold.check(case, nm, v + 1)
	# run-length encoding of chromosome
	v = f.get_data('$chromosome')
	assert isinstance(v, tuple) and len(v) == 2
	gold.check(case, '$chromosome@values', v[0])
	gold.check(case, '$chromosome@lengths', v[1])


@pytest.mark.parametrize('case', [ s for s in CASES if s[:2] != 'ds' ])
def test_genotype(gold, open_file, case):
	fk = case.split('_')[0]
	f = open_file(fk)
	set_case_filter(f, gold, case)
	# a missing value is -1
	for nm in VARS_GENO:
		v = f.get_data(nm)
		gold.check(case, nm, v, na=-1)
		# the last variant of small.gds has 71 alleles, so that the
		# genotypes of all variants can not be stored in bytes
		assert v.dtype == (np.int32 if case == 'small_all' else np.int8)
	dm = f.summary('genotype')['seldim']
	assert f.get_data('genotype').shape == dm
	assert f.get_data('$dosage').shape == dm[:2]


@pytest.mark.parametrize('case', ['ceu_all', 'ceu_sub', 'small_all',
	'small_sub'])
def test_no_padding(gold, open_file, case):
	fk = case.split('_')[0]
	f = open_file(fk)
	set_case_filter(f, gold, case)
	vars = ['annotation/info/AA', 'annotation/info/DP']
	if fk == 'small':
		vars += ['annotation/format/DP', 'annotation/format/HQ']
	for nm in vars:
		gold.check(case, nm + '#nopad', f.get_data(nm, pad_na=False))


@pytest.mark.parametrize('case', ['ceu_sub', 'small_all', 'small_sub'])
def test_to_list(gold, open_file, case):
	fk = case.split('_')[0]
	f = open_file(fk)
	set_case_filter(f, gold, case)
	vars = { 'ceu': ['annotation/info/AA'],
		'small': ['annotation/info/VT', 'annotation/info/AF',
			'annotation/format/AD', 'annotation/format/DP'] }[fk]
	nvar = f.summary()['num_variant_sel']
	if fk == 'small':
		# a fixed number of values per variant: always a 2-d array
		v = f.get_data('annotation/info/CI', pad_na=False, to_list=True)
		assert isinstance(v, np.ndarray) and v.shape == (nvar, 2)
	for nm in vars:
		v = f.get_data(nm, pad_na=False)
		lst = f.get_data(nm, pad_na=False, to_list=True)
		assert isinstance(v, ps.VarData)
		assert isinstance(lst, list) and len(lst) == nvar
		assert [ len(x) for x in lst ] == v.length.tolist()
		assert v.data.shape[0] == v.length.sum()
		k = 0
		for x in lst:
			assert x.dtype == v.data.dtype
			assert x.shape[1:] == v.data.shape[1:]
			assert x.tolist() == v.data[k:k+len(x)].tolist()
			k += len(x)


@pytest.mark.parametrize('case', ['kg_sub', 'ceu_sub', 'small_all',
	'small_sub'])
def test_dosage_sparse(gold, open_file, case):
	scipy_sparse = pytest.importorskip('scipy.sparse')
	fk = case.split('_')[0]
	f = open_file(fk)
	set_case_filter(f, gold, case)
	for nm, nm_sp in (('$dosage_alt', '$dosage_sp'),
			('$dosage_alt2', '$dosage_sp2')):
		d = f.get_data(nm).astype(np.float64)
		d[d < 0] = np.nan
		m = f.get_data(nm_sp)
		assert scipy_sparse.issparse(m)
		assert m.shape == d.shape
		np.testing.assert_array_equal(m.toarray(), d)


def test_multiple_variables(open_file):
	f = open_file('ceu')
	f.set_filter(variant_sel=slice(0, 10), sample_sel=slice(0, 5))
	v = f.get_data(['position', 'genotype', 'annotation/info/AA'])
	assert list(v) == ['position', 'genotype', 'annotation/info/AA']
	assert v['position'].shape == (10,)
	assert v['genotype'].shape == (10, 5, 2)
	assert v['annotation/info/AA'].shape == (10,)
	with pytest.raises(TypeError):
		f.get_data([])
	with pytest.raises(RuntimeError):
		f.get_data('unknown')


def test_empty_selection(open_file):
	f = open_file('ceu')
	f.set_filter(variant_sel=[], sample_sel=slice(0, 5))
	assert f.get_data('position').shape == (0,)
	assert f.get_data('genotype').shape == (0, 5, 2)
	assert f.get_data('$dosage').shape == (0, 5)
	assert f.get_data('annotation/info/AA').shape == (0,)
	assert f.allele_freq().shape == (0,)
	f.set_filter(variant_sel=slice(0, 4), sample_sel=[])
	assert f.get_data('genotype').shape == (4, 0, 2)
	assert f.get_data('sample.id').shape == (0,)
	assert np.all(np.isnan(f.allele_freq()))
