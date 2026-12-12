# Tests of the compatibility with pycorearray in read-only mode: a file opened
# by pyseqarray is a pycorearray.gdsfile, and all functions of pycorearray for
# reading should give the same results as a file opened by pycorearray

import contextlib
import hashlib
import io
import numpy as np
import pytest
import pycorearray
import pyseqarray as ps
from conftest import FILES


@pytest.fixture(params=list(FILES))
def two_files(request):
	"""the same file opened by pyseqarray and by pycorearray"""
	fn = FILES[request.param]
	f = ps.open(fn)
	g = pycorearray.gdsfile()
	g.open(fn, allow_dup=True)
	yield f, g
	f.close()
	g.close()


def all_nodes(file):
	"""the paths of all nodes except the root, including the hidden nodes"""
	rv = []
	def enum(node, prefix):
		for nm in node.ls(inc_hidden=True):
			rv.append(prefix + nm)
			n = node.index(nm)
			if n.description()['type'] in ('Folder', 'VFolder'):
				enum(n, prefix + nm + '/')
	enum(file.root(), '')
	return rv


def is_array(node):
	return node.description()['dim'] is not None


def check_same(a, b, what):
	__tracebackhide__ = True
	assert type(a) is type(b), what
	if isinstance(a, np.ndarray):
		assert a.dtype == b.dtype and a.shape == b.shape, what
		if a.dtype.kind == 'O':
			assert a.tolist() == b.tolist(), what
		else:
			np.testing.assert_array_equal(a, b, err_msg=what)
	elif isinstance(a, dict):
		assert list(a) == list(b), what
		for k in a: check_same(a[k], b[k], '%s: %s' % (what, k))
	elif isinstance(a, (list, tuple)):
		assert len(a) == len(b), what
		for x, y in zip(a, b): check_same(x, y, what)
	elif isinstance(a, float):
		np.testing.assert_equal(a, b, err_msg=what)
	else:
		assert a == b, what


def use_seqarray(f):
	"""use the functions of pyseqarray, and leave a filter"""
	f.reset_filter()
	s = f.summary()
	nv, ns = s['num_variant'], s['num_sample']
	f.set_filter(variant_sel=np.arange(1, nv, 3), sample_sel=np.arange(0, ns, 2))
	for nm in ('sample.id', 'position', 'chromosome', 'allele', '$chrom_pos'):
		f.get_data(nm)
	if f.index('genotype/data', silent=True) is not None:
		f.get_data('genotype'); f.get_data('$dosage')
		f.allele_freq()
	for folder in ('annotation/info', 'annotation/format'):
		n = f.index(folder, silent=True)
		for nm in (n.ls() if n is not None else []):
			f.get_data(folder + '/' + nm)


def printed(fun, *args, **kwargs):
	s = io.StringIO()
	with contextlib.redirect_stdout(s): fun(*args, **kwargs)
	return s.getvalue()


def test_class():
	assert issubclass(ps.SeqVarGDSFile, pycorearray.gdsfile)
	# the methods for reading are not replaced
	own = { k for k in vars(ps.SeqVarGDSFile) if not k.startswith('_') }
	base = { k for k in vars(pycorearray.gdsfile) if not k.startswith('_') }
	assert own & base == {'create', 'open', 'close'}


def test_file(two_files):
	f, g = two_files
	for i in range(2):
		assert f.filename == g.filename
		assert f.filesize() == g.filesize()
		assert f.diagnosis() == g.diagnosis()
		assert type(f.root()) is pycorearray.gdsnode
		for arg in ({}, {'attribute': True}, {'all': True}):
			assert printed(f.show, **arg) == printed(g.show, **arg)
		assert f.index('a/b/c', silent=True) is None
		with pytest.raises(Exception):
			f.index('a/b/c')
		use_seqarray(f)


def test_node(two_files):
	f, g = two_files
	nodes = all_nodes(g)
	assert all_nodes(f) == nodes
	for i in range(2):
		for nm in [''] + nodes:
			a = f.index(nm) if nm else f.root()
			b = g.index(nm) if nm else g.root()
			assert type(a) is pycorearray.gdsnode
			assert a.name() == b.name()
			assert a.name(True) == b.name(True)
			check_same(a.description(), b.description(), nm)
			check_same(a.getattr(), b.getattr(), nm)
			assert printed(a.show, True, True) == printed(b.show, True, True)
			if is_array(b):
				assert a.is_sparse() == b.is_sparse()
			else:
				assert a.ls() == b.ls()
				for s in a.ls(): assert a.exist(s)
				assert not a.exist('abc')
		use_seqarray(f)


def test_read(two_files):
	f, g = two_files
	rand = np.random.RandomState(100)
	nodes = [ nm for nm in all_nodes(g) if is_array(g.index(nm)) ]
	assert len(nodes) > 5
	# these nodes are used before and after calling pyseqarray
	hold = { nm: f.index(nm) for nm in nodes }
	for i in range(2):
		for nm in nodes:
			a, b = hold[nm], g.index(nm)
			dim = b.description()['dim']
			# the filter of pyseqarray is not used
			check_same(a.read(), b.read(), nm)
			if min(dim) <= 0: continue
			small = np.prod(dim) < 1000000   # otherwise it is slow
			if small:
				assert a.digest() == b.digest()
				check_same(a.summarize(), b.summarize(), nm)
			start = [ rand.randint(n) for n in dim ]
			count = [ rand.randint(1, n - st + 1) for n, st in zip(dim, start) ]
			check_same(a.read(start, count), b.read(start, count), nm)
			check_same(a.read([0]*len(dim), [1] + [-1]*(len(dim)-1)),
				b.read([0]*len(dim), [1] + [-1]*(len(dim)-1)), nm)
			sel = [ rand.rand(n) < 0.3 for n in dim ]
			for s in sel: s[rand.randint(len(s))] = True
			check_same(a.readex(sel), b.readex(sel), nm)
			sel[0] = None
			check_same(a.readex(sel), b.readex(sel), nm)
			if small and b.read().dtype.kind in 'iu':
				for cvt in ('int32', 'int64', 'utf8'):
					check_same(a.read(cvt=cvt), b.read(cvt=cvt), nm)
		use_seqarray(f)


def test_apply_gdsn(two_files):
	f, g = two_files
	use_seqarray(f)
	a = f.index('sample.id').apply(0, str, as_is='list')
	assert a == g.index('sample.id').apply(0, str, as_is='list')
	assert a == f.index('sample.id').read().tolist()
	n = g.index('genotype/data', silent=True)
	if n is not None and np.prod(n.description()['dim']) < 1000000:
		fun = lambda x: int(x.sum())
		check_same(f.index('genotype/data').apply(1, fun, as_is='unlist'),
			n.apply(1, fun, as_is='unlist'), 'genotype/data')


def test_results_of_pyseqarray(two_files):
	# reading via pycorearray does not change the results of pyseqarray
	f, g = two_files
	use_seqarray(f)
	names = ['sample.id', 'variant.id', 'position', 'chromosome', 'allele',
		'$chrom_pos', '$num_allele', '$sample_index', '$variant_index']
	if f.index('genotype/data', silent=True) is not None:
		names += ['genotype', '$dosage']
	for folder in ('annotation/info', 'annotation/format'):
		n = f.index(folder, silent=True)
		if n is not None:
			names += [ folder + '/' + nm for nm in n.ls() ]
	v1 = [ f.get_data(nm) for nm in names ]
	for nm in all_nodes(f):
		n = f.index(nm)
		if is_array(n):
			n.cache()
			n.read()
	for nm, v in zip(names, v1):
		w = f.get_data(nm)
		if isinstance(v, ps.VarData):
			v, w = tuple(v), tuple(w)
		check_same(w, v, nm)


@pytest.mark.parametrize('name', ['genotype', 'position', 'allele',
	'annotation/format/DP'])
def test_read_in_callback(name):
	# read the same node via pycorearray in the function of apply()
	path = {'genotype': 'genotype/data', 'annotation/format/DP':
		'annotation/format/DP/data'}.get(name, name)
	with ps.open(FILES['ceu']) as f:
		f.set_filter(variant_sel=np.arange(0, 1348, 4))
		n = f.index(path)
		d = n.description()['dim']
		v1 = f.apply(name, lambda x: x, as_is='list')
		rand = np.random.RandomState(1)
		allv = n.read()
		def fun(x):
			i = rand.randint(d[0])
			st, cnt = [i] + [0]*(len(d)-1), [1] + [-1]*(len(d)-1)
			v = n.read(st, cnt)
			assert np.array_equal(v, allv[i:i+1])
			return x
		v2 = f.apply(name, fun, as_is='list')
		assert len(v1) == len(v2) == 337
		for x, y in zip(v1, v2):
			assert np.array_equal(x, y)


def test_nodes_after_closing():
	f = ps.open(FILES['small'])
	n = f.index('position'); r = f.root()
	f.get_data('position')
	f.close()
	for fun in (n.read, n.description, n.name, r.ls, f.root, f.filesize):
		with pytest.raises(Exception):
			fun()
	# the nodes of the closed file are not used for a new one
	with ps.open(FILES['ceu']) as f:
		with pytest.raises(Exception):
			n.read()
		assert len(f.index('position').read()) == 1348


def test_write_errors():
	# the file is not changed in read-only mode, and there is no crash;
	# putattr(), delattr(), rename() and assign() are not called, since
	# pycorearray (0.2.1) does not check whether the file is read-only in these
	# functions and the process is terminated when the file is closed
	fn = FILES['small']
	def md5():
		with open(fn, 'rb') as h: return hashlib.md5(h.read()).hexdigest()
	m = md5()
	with ps.open(fn) as f:
		f.set_filter(variant_sel=np.arange(10))
		pos, gt = f.get_data('position'), f.get_data('genotype')
		allpos = f.index('position').read()
		nodes = all_nodes(f)
		for fun in (
				lambda r, p: r.add('x', np.arange(3)),
				lambda r, p: r.add('position', np.arange(3), replace=True),
				lambda r, p: r.addfolder('x'),
				lambda r, p: r.addfile('x', __file__),
				lambda r, p: r.copyto('x', p),
				lambda r, p: r.delete('position'),
				lambda r, p: r.index('genotype').delete(force=True),
				lambda r, p: p.delete(),
				lambda r, p: p.append(np.arange(3)),
				lambda r, p: p.write(np.arange(3), [0], [3]),
				lambda r, p: p.setdim([10]),
				lambda r, p: p.compression(''),
				lambda r, p: p.moveto(r.index('sample.id'))):
			# the node should be found again after a failure of delete()
			r, p = f.root(), f.index('position')
			with pytest.raises(Exception):
				fun(r, p)
			assert np.array_equal(f.index('position').read(), allpos)
		f.sync()
		f.index('position').readmode()
		assert all_nodes(f) == nodes
		assert np.array_equal(f.get_data('position'), pos)
		assert np.array_equal(f.get_data('genotype'), gt)
		assert np.array_equal(f.index('position').read(), allpos)
		assert f.root().getattr()['FileFormat'] == 'SEQ_ARRAY'
	assert md5() == m
