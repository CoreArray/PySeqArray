import os

from setuptools import setup, Extension
from setuptools.command.build_ext import build_ext
import numpy
import pycorearray


class build_ext_cppstd(build_ext):
	"""Apply the C++ standard flag to C++ translation units only.

	src/LinkGDS.c is a C source; clang rejects -std=c++NN on C files, so the
	flag must not be passed globally.
	"""
	CXX_STD = '-std=c++11'

	def build_extension(self, ext):
		orig_compile = self.compiler._compile

		def _compile(obj, src, ext_, cc_args, extra_postargs, pp_opts):
			postargs = list(extra_postargs)
			if src.endswith(('.cpp', '.cxx', '.cc', '.C')):
				postargs = [self.CXX_STD] + postargs
			return orig_compile(obj, src, ext_, cc_args, postargs, pp_opts)

		self.compiler._compile = _compile
		try:
			super().build_extension(ext)
		finally:
			self.compiler._compile = orig_compile


# the C++ sources ported from the SeqArray R package (see src/UPSTREAM.md),
# and the Python binding
src_fnlst = [ os.path.join('src', fn) for fn in [
	'vectorization.cpp',
	'Index.cpp',
	'ReadByVariant.cpp',
	'ReadByUnit.cpp',
	'GetData.cpp',
	'Methods.cpp',
	'SeqArray.cpp',
	'PySeqArray.cpp',
	'LinkGDS.c' ] ]

ext = Extension(
	'pyseqarray.ccall',
	src_fnlst,
	include_dirs = [ pycorearray.get_include(), numpy.get_include() ],
	define_macros = [
		('USING_PYTHON', None),
		('NPY_NO_DEPRECATED_API', 'NPY_1_7_API_VERSION'),
		# oldest NumPy the binary runs on; keep in sync with pyproject.toml
		('NPY_TARGET_VERSION', 'NPY_1_25_API_VERSION'),
	],
	extra_compile_args = [ '-O2' ],
)

setup(ext_modules=[ext], cmdclass={'build_ext': build_ext_cppstd})
