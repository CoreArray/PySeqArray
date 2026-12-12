# Tests of multiple processes

import os
import numpy as np
import pytest
import pyseqarray as ps
import parallel_funs as pf
from conftest import FILES


def _equal(a, b):
	if isinstance(a, dict):
		assert list(a) == list(b)
		for k in a: _equal(a[k], b[k])
	elif isinstance(a, list):
		assert len(a) == len(b)
		for x, y in zip(a, b): _equal(x, y)
	else:
		assert a.dtype == b.dtype
		np.testing.assert_array_equal(a, b)


@pytest.mark.parametrize('fk', ['small', 'ds'])
def test_parallel_stats(open_file, fk):
	# the results should be the same as a single process
	f = open_file(fk)
	nv = f.summary()['num_variant']
	f.set_filter(sample_sel=slice(1, None, 2), variant_sel=slice(2, None, 3))
	n = f.summary()['num_variant_sel']
	alt = np.array([ s.split(',')[0] for s in f.get_data('$alt') ],
		dtype=object)
	idx = np.arange(n) % 3
	funs = [
		lambda p: f.missing_rate(parallel=p),
		lambda p: f.missing_rate(False, parallel=p),
		lambda p: f.missing_rate(None, parallel=p),
		lambda p: f.allele_freq(parallel=p),
		lambda p: f.allele_freq(1, minor=True, parallel=p),
		lambda p: f.allele_freq(idx, parallel=p),
		lambda p: f.allele_freq(alt, parallel=p),
		lambda p: f.allele_count(alt, parallel=p),
		lambda p: f.af_ac_missing(minor=True, ns=True, parallel=p),
	]
	if fk == 'small':
		funs.append(lambda p: f.allele_count(None, parallel=p))
	for fun in funs:
		_equal(fun(None), fun(2))

	# the filter
	f.filter_push()
	f.set_filter_cond(maf=0.02)
	v1 = f.get_data('$variant_index')
	f.filter_pop()
	f.set_filter_cond(maf=0.02, parallel=2)
	_equal(v1, f.get_data('$variant_index'))


@pytest.mark.parametrize('ncpu', [None, 1, 3])
def test_parallel(open_file, ncpu):
	f = open_file('small')
	f.set_filter(sample_sel=slice(0, 10), variant_sel=slice(5, 105, 2))
	idx = f.get_data('$variant_index')
	# a list of the values
	v = f.parallel(pf.get_index, ncpu=ncpu)
	assert isinstance(v, list) and len(v) == (ncpu or 1)
	np.testing.assert_array_equal(np.concatenate(v), idx)
	# combine
	v = f.parallel(pf.get_index, ncpu=ncpu, combine='concat')
	np.testing.assert_array_equal(v, idx)
	assert f.parallel(pf.get_index, ncpu=ncpu, combine='none') is None
	v = f.parallel(pf.get_count, 0, 'x', ncpu=ncpu,
		combine=lambda a, b: (a[0] + b[0], a[1] + b[1]))
	assert v == (50, 'x' * (ncpu or 1))
	# split by sample
	v = f.parallel(pf.get_sample_index, ncpu=ncpu, split='by_sample',
		combine='concat')
	assert v.tolist() == list(range(10))
	v = f.parallel(pf.get_index, ncpu=ncpu, split='by_sample')
	assert all(x.tolist() == idx.tolist() for x in v)
	# no split
	v = f.parallel(pf.get_index, ncpu=ncpu, split='none')
	assert all(x.tolist() == idx.tolist() for x in v)
	# the flag of selection
	v = f.parallel(pf.get_flag, 1, ncpu=ncpu, selection_flag=True)
	for flag, x in v:
		assert flag.dtype == np.bool_ and flag.shape == idx.shape
		np.testing.assert_array_equal(idx[flag] + 1, x)
	assert np.sum([ x[0] for x in v ], axis=0).tolist() == [1] * len(idx)
	# the filter is not changed
	np.testing.assert_array_equal(f.get_data('$variant_index'), idx)


def test_parallel_process(open_file):
	f = open_file('small')
	assert f.parallel(pf.get_pid) == [ os.getpid() ]
	assert os.getpid() not in f.parallel(pf.get_pid, ncpu=2)
	with pytest.raises(KeyError, match='in a child process'):
		f.parallel(pf.raise_error, ncpu=2)
	with pytest.raises(ValueError):
		f.parallel(pf.get_pid, ncpu=2, split='unknown')
	with pytest.raises(ValueError):
		f.parallel(pf.get_index, combine='unknown')


def test_parallel_more_processes(open_file):
	# more processes than variants
	f = open_file('small')
	f.set_filter(variant_sel=[4, 8])
	v = f.parallel(pf.get_index, ncpu=4, combine='concat')
	assert v.tolist() == [4, 8]
	np.testing.assert_array_equal(f.allele_freq(parallel=4), f.allele_freq())
	np.testing.assert_array_equal(f.missing_rate(False, parallel=4),
		f.missing_rate(False))
	# no variant
	f.set_filter(variant_sel=[])
	assert f.allele_freq(parallel=2).shape == (0,)
