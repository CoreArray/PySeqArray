// ===========================================================
//
// ReadByUnit.cpp: Read data variant by units of selected variants
//
// Copyright (C) 2019-2024    Xiuwen Zheng
//
// This file is part of SeqArray.
//
// SeqArray is free software: you can redistribute it and/or modify it
// under the terms of the GNU General Public License Version 3 as
// published by the Free Software Foundation.
//
// SeqArray is distributed in the hope that it will be useful, but
// WITHOUT ANY WARRANTY; without even the implied warranty of
// MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
// GNU General Public License for more details.
//
// You should have received a copy of the GNU General Public License
// along with SeqArray.
// If not, see <http://www.gnu.org/licenses/>.

#include "Index.h"
#include "Index.h"


using namespace SeqArray;

/// Pos: the positions in ascending order, Idx: the indices of variants
///   return a list of the start positions and the indices for each window
COREARRAY_DLL_LOCAL SEXP SEQ_Unit_SlidingWindows(SEXP Pos, SEXP Idx,
	SEXP WinSize, SEXP WinShift, SEXP WinStart, SEXP DupFlag)
{
	const int n = Rf_length(Pos);
	const int *pos = INTEGER(Pos), *idx = INTEGER(Idx);
	const C_Int64 winsize  = Rf_asInteger(WinSize);
	const C_Int64 winshift = Rf_asInteger(WinShift);
	const C_Int64 winstart = Rf_asInteger(WinStart);
	const bool duprmflag = (Rf_asLogical(DupFlag) == TRUE);
	if (Rf_length(Idx) != n)
		Rf_error("Invalid length of the variant indices.");
	if (winsize <= 0 || winshift <= 0)
		Rf_error("The window size and the shift should be positive.");

	SEXP rv_ans, rv_st, rv_lst;
	// the 1st pass: get the total number of windows; the 2nd: save the results
	for (int pass=0; pass < 2; pass++)
	{
		int i=0, num=0;
		int old_i=0, old_i2=0;
		C_Int64 w_start = winstart;
		while (i < n)
		{
			while (i<n && pos[i]<w_start) i++;
			const C_Int64 wend = w_start + winsize;
			const int i2 = i;
			while (i<n && pos[i]<wend) i++;
			// the variants in the window: i2, ..., i-1
			if (!duprmflag || ((i > i2) && (i!=old_i || i2!=old_i2)))
			{
				old_i = i; old_i2 = i2;
				if (pass > 0)
				{
					INTEGER(rv_st)[num] = (int)w_start;
					SEXP v = NEW_INTEGER(i - i2);
					if (i > i2)
						memcpy(INTEGER(v), idx + i2, sizeof(int)*(i - i2));
					SET_ELEMENT(rv_lst, num, v);
				}
				num++;
			}
			w_start += winshift;
			if (winshift < winsize) i = i2;
		}
		if (pass == 0)
		{
			rv_ans = PROTECT(NEW_LIST(2));
			rv_st  = PROTECT(NEW_INTEGER(num));
			rv_lst = PROTECT(NEW_LIST(num));
			SET_ELEMENT(rv_ans, 0, rv_st);
			SET_ELEMENT(rv_ans, 1, rv_lst);
		}
	}

	UNPROTECT(3);
	return rv_ans;
}

PY_EXPORT6(SEQ_Unit_SlidingWindows)
