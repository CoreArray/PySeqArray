# Tests of opening a file and the summary

import os
import doctest
import numpy as np
import pytest
import pycorearray
import pyseqarray as ps
from conftest import FILES


def test_version():
	assert isinstance(ps.__version__, str)
	assert isinstance(ps.system(), dict)


def test_example_path():
	assert os.path.isdir(ps.example_path())
	for fn in ('1KG_phase1_release_v3_chr22.gds', 'CEU_Exon.gds',
			'Imputed_dosages.gds'):
		assert os.path.isfile(ps.example_path(fn))


def test_open_close():
	fn = FILES['small']
	f = ps.open(fn)
	assert isinstance(f, ps.SeqVarGDSFile)
	assert isinstance(f, pycorearray.gdsfile)
	assert f.summary()['num_variant'] == 147
	f.close()
	with pytest.raises(Exception):
		f.get_data('variant.id')
	f.close()    # no error when it is closed twice
	# open again
	f.open(fn)
	assert len(f.get_data('sample.id')) == 24
	f.close()
	with ps.open(fn) as f:
		assert len(f.get_data('sample.id')) == 24
	assert f.fileid < 0
	with pytest.raises(NotImplementedError):
		ps.SeqVarGDSFile().create('test.gds')


def test_open_twice():
	fn = FILES['small']
	with ps.open(fn) as f1:
		with pytest.raises(Exception):
			ps.open(fn)
		with ps.open(fn, allow_dup=True) as f2:
			# the filters are independent
			f1.set_filter(variant_sel=[1])
			f2.set_filter(variant_sel=[2, 3])
			assert f1.get_data('$variant_index').tolist() == [1]
			assert f2.get_data('$variant_index').tolist() == [2, 3]
		assert f1.get_data('$variant_index').tolist() == [1]


def test_open_errors(tmp_path):
	with pytest.raises(Exception):
		ps.open(str(tmp_path / 'not_exist.gds'))
	for fmt, msg in ((None, 'not a SeqArray GDS file'),
			('SNP_ARRAY', 'SNP GDS file'), ('XX', 'not a SeqArray GDS file')):
		fn = str(tmp_path / ('%s.gds' % fmt))
		f = pycorearray.gdsfile()
		f.create(fn)
		if fmt: f.root().putattr('FileFormat', fmt)
		f.close()
		# the file is closed after the error, so the error is the same
		for i in range(2):
			with pytest.raises(ValueError, match=msg):
				ps.open(fn)


def test_summary(open_file):
	f = open_file('small')
	f.set_filter(sample_sel=slice(0, 5), variant_sel=slice(50, 80))
	v = f.summary()
	assert v['filename'] == f.filename and v['version'] == 'v1.0'
	assert (v['ploidy'], v['num_sample'], v['num_variant']) == (2, 24, 147)
	assert (v['num_sample_sel'], v['num_variant_sel']) == (5, 30)
	assert v['info'] == ['NS', 'DP', 'AF', 'AC', 'AA', 'DB', 'VT', 'MQ', 'CI']
	assert v['format'] == ['DP', 'GQ', 'AD', 'HQ', 'FT']
	assert f.summary('genotype') == { 'dim': (147, 24, 2),
		'seldim': (30, 5, 2) }
	assert f.summary('chromosome') == { '1': 10, '2': 20 }
	f.reset_filter()
	assert f.summary('chromosome') == { '1': 60, '2': 45, 'X': 30, 'MT': 12 }
	assert f.summary('variant.id') == 147
	with pytest.raises(Exception):
		f.summary('unknown')
	# no genotype
	f = open_file('ds')
	v = f.summary()
	assert v['ploidy'] is None and v['format'] == ['DS']


def test_get_data_errors(open_file):
	f = open_file('small')
	for nm in ('unknown', 'annotation/info/unknown', '$unknown',
			'annotation/format/unknown', ''):
		with pytest.raises(Exception):
			f.get_data(nm)
	with pytest.raises(TypeError):
		f.get_data([])
	with pytest.raises(TypeError):
		f.get_data(['position', 1])
	# no genotype
	f = open_file('ds')
	with pytest.raises(Exception):
		f.get_data('genotype')


def test_docstrings():
	# the examples in the documentation
	opt = np.get_printoptions()
	res = doctest.testmod(ps, extraglobs={'ps': ps, 'np': np})
	assert res.attempted > 100
	assert res.failed == 0
	np.set_printoptions(**opt)
