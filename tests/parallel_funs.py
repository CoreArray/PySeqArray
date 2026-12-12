# Functions called in the child processes, see test_parallel.py

import os


def get_index(f):
	return f.get_data('$variant_index')

def get_sample_index(f):
	return f.get_data('$sample_index')

def get_flag(f, flag, a):
	return (flag, f.get_data('$variant_index') + a)

def get_count(f, a, b):
	return (f.summary()['num_variant_sel'] + a, b)

def get_pid(f):
	return os.getpid()

def raise_error(f):
	raise KeyError('in a child process')
