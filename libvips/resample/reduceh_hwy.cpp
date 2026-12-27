/* 22/07/23 kleisauke
 * 	- from reducev_hwy.cpp
 * 02/12/23 kleisauke
 * 	- prefer use of Dup128VecFromValues
 */

/*

	This file is part of VIPS.

	VIPS is free software; you can redistribute it and/or modify
	it under the terms of the GNU Lesser General Public License as published by
	the Free Software Foundation; either version 2 of the License, or
	(at your option) any later version.

	This program is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU Lesser General Public License for more details.

	You should have received a copy of the GNU Lesser General Public License
	along with this program; if not, write to the Free Software
	Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA
	021100301  USA

 */

/*

	These files are distributed with VIPS - http://www.vips.ecs.soton.ac.uk

 */

#ifdef HAVE_CONFIG_H
#include <config.h>
#endif /*HAVE_CONFIG_H*/
#include <glib/gi18n-lib.h>

#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <cmath>

#include <vips/vips.h>
#include <vips/vector.h>
#include <vips/debug.h>
#include <vips/internal.h>

#include "presample.h"

#ifdef HAVE_HWY

#undef HWY_TARGET_INCLUDE
#define HWY_TARGET_INCLUDE "libvips/resample/reduceh_hwy.cpp"
#include <hwy/foreach_target.h>
#include <hwy/highway.h>

namespace HWY_NAMESPACE {

using namespace hwy::HWY_NAMESPACE;

using DI32 = ScalableTag<int32_t>;
using DI16 = ScalableTag<int16_t>;
using DI8 = ScalableTag<int8_t>;
using DU8 = ScalableTag<uint8_t>;
constexpr DU8 du8;
constexpr Rebind<uint8_t, DI32> du8x32;
constexpr DI8 di8;
constexpr DI16 di16;
constexpr DI32 di32;

#if HWY_IS_BIG_ENDIAN
#define HWY_ENDIAN_LOHI(lo, hi) hi, lo
#else
#define HWY_ENDIAN_LOHI(lo, hi) lo, hi
#endif

HWY_ATTR void
vips_reduceh_uchar_hwy(VipsPel *pout, VipsPel *pin,
	int32_t n, int32_t width, int32_t bands,
	int16_t *HWY_RESTRICT cs[VIPS_TRANSFORM_SCALE + 1],
	double X, double hshrink)
{
#if HWY_TARGET != HWY_SCALAR
	const auto initial = Set(di32, VIPS_INTERPOLATE_SCALE >> 1);

#ifdef HAVE_HWY_1_1_0
	/*  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
	 * r0 g0 b0 r1 g1 b1 r2 g2 b2 r3 g3 b3
	 */
	const auto shuf3_lo = Dup128VecFromValues(di8,
		HWY_ENDIAN_LOHI(0, -1), HWY_ENDIAN_LOHI(3, -1),
		HWY_ENDIAN_LOHI(1, -1), HWY_ENDIAN_LOHI(4, -1),
		HWY_ENDIAN_LOHI(2, -1), HWY_ENDIAN_LOHI(5, -1),
		-1, -1, -1, -1);
	const auto shuf3_hi = Dup128VecFromValues(di8,
		HWY_ENDIAN_LOHI(6, -1), HWY_ENDIAN_LOHI(9, -1),
		HWY_ENDIAN_LOHI(7, -1), HWY_ENDIAN_LOHI(10, -1),
		HWY_ENDIAN_LOHI(8, -1), HWY_ENDIAN_LOHI(11, -1),
		-1, -1, -1, -1);

	/*  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
	 * r0 g0 b0 a0 r1 g1 b1 a1 r2 g2 b2 a2 r3 g3 b3 a3
	 */
	const auto shuf4_lo = Dup128VecFromValues(di8,
		HWY_ENDIAN_LOHI(0, -1), HWY_ENDIAN_LOHI(4, -1),
		HWY_ENDIAN_LOHI(1, -1), HWY_ENDIAN_LOHI(5, -1),
		HWY_ENDIAN_LOHI(2, -1), HWY_ENDIAN_LOHI(6, -1),
		HWY_ENDIAN_LOHI(3, -1), HWY_ENDIAN_LOHI(7, -1));
	const auto shuf4_hi = Dup128VecFromValues(di8,
		HWY_ENDIAN_LOHI(8, -1), HWY_ENDIAN_LOHI(12, -1),
		HWY_ENDIAN_LOHI(9, -1), HWY_ENDIAN_LOHI(13, -1),
		HWY_ENDIAN_LOHI(10, -1), HWY_ENDIAN_LOHI(14, -1),
		HWY_ENDIAN_LOHI(11, -1), HWY_ENDIAN_LOHI(15, -1));

	const auto shuf_lo = BitCast(di16, bands == 3 ? shuf3_lo : shuf4_lo);
	const auto shuf_hi = BitCast(di16, bands == 3 ? shuf3_hi : shuf4_hi);
#else
	/*  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
	 * r0 g0 b0 r1 g1 b1 r2 g2 b2 r3 g3 b3
	 */
	alignas(16) static constexpr int8_t tbl3_lo[16] = {
		HWY_ENDIAN_LOHI(0, -1), HWY_ENDIAN_LOHI(3, -1),
		HWY_ENDIAN_LOHI(1, -1), HWY_ENDIAN_LOHI(4, -1),
		HWY_ENDIAN_LOHI(2, -1), HWY_ENDIAN_LOHI(5, -1),
		-1, -1, -1, -1
	};
	alignas(16) static constexpr int8_t tbl3_hi[16] = {
		HWY_ENDIAN_LOHI(6, -1), HWY_ENDIAN_LOHI(9, -1),
		HWY_ENDIAN_LOHI(7, -1), HWY_ENDIAN_LOHI(10, -1),
		HWY_ENDIAN_LOHI(8, -1), HWY_ENDIAN_LOHI(11, -1),
		-1, -1 -1, -1
	};

	/*  0  1  2  3  4  5  6  7  8  9 10 11 12 13 14 15
	 * r0 g0 b0 a0 r1 g1 b1 a1 r2 g2 b2 a2 r3 g3 b3 a3
	 */
	alignas(16) static constexpr int8_t tbl4_lo[16] = {
		HWY_ENDIAN_LOHI(0, -1), HWY_ENDIAN_LOHI(4, -1),
		HWY_ENDIAN_LOHI(1, -1), HWY_ENDIAN_LOHI(5, -1),
		HWY_ENDIAN_LOHI(2, -1), HWY_ENDIAN_LOHI(6, -1),
		HWY_ENDIAN_LOHI(3, -1), HWY_ENDIAN_LOHI(7, -1)
	};
	alignas(16) static constexpr int8_t tbl4_hi[16] = {
		HWY_ENDIAN_LOHI(8, -1), HWY_ENDIAN_LOHI(12, -1),
		HWY_ENDIAN_LOHI(9, -1), HWY_ENDIAN_LOHI(13, -1),
		HWY_ENDIAN_LOHI(10, -1), HWY_ENDIAN_LOHI(14, -1),
		HWY_ENDIAN_LOHI(11, -1), HWY_ENDIAN_LOHI(15, -1)
	};

	const auto shuf_lo = BitCast(di16,
		LoadDup128(di8, bands == 3 ? tbl3_lo : tbl4_lo));
	const auto shuf_hi = BitCast(di16,
		LoadDup128(di8, bands == 3 ? tbl3_hi : tbl4_hi));
#endif

	for (int32_t x = 0; x < width; ++x) {
		const int ix = (int) X;
		const int sx = X * VIPS_TRANSFORM_SCALE * 2;
		const int six = sx & (VIPS_TRANSFORM_SCALE * 2 - 1);
		const int tx = (six + 1) >> 1;
		const int16_t *k = cs[tx];

		auto *HWY_RESTRICT p = (uint8_t *) pin + ix * bands;
		auto *HWY_RESTRICT q = (uint8_t *) pout + x * bands;

#if HWY_ARCH_X86 || HWY_ARCH_WASM || HWY_TARGET == HWY_EMU128
		/* Initialize the sum with the addition on x86 and Wasm,
		 * avoids an extra add instruction. Should be safe given
		 * that only one accumulator is used.
		 */
		auto sum0 = initial;
#else
		auto sum0 = Zero(di32);
#endif
		auto sum1 = Zero(di32); /* unused on x86 and Wasm */

		int32_t i = 0;
		for (; i + 4 <= n; i += 4) {
			/* Load four coefficients.
			 */
			auto mmk_lo = BitCast(di16, Set(di32, *(int32_t *) &k[i]));
			auto mmk_hi = BitCast(di16, Set(di32, *(int32_t *) &k[i + 2]));

			auto source = LoadU(du8, p);
			p += bands * 4;

			auto pix = TableLookupBytesOr0(source, shuf_lo);

			sum0 = ReorderWidenMulAccumulate(di32, pix, mmk_lo, sum0,
				/* byref */ sum1);

			pix = TableLookupBytesOr0(source, shuf_hi);

			sum0 = ReorderWidenMulAccumulate(di32, pix, mmk_hi, sum0,
				/* byref */ sum1);
		}
		for (; i + 2 <= n; i += 2) {
			/* Load two coefficients at once.
			 */
			auto mmk_lo = BitCast(di16, Set(di32, *(int32_t *) &k[i]));

			auto source = LoadU(du8, p);
			p += bands * 2;

			auto pix = TableLookupBytesOr0(source, shuf_lo);

			sum0 = ReorderWidenMulAccumulate(di32, pix, mmk_lo, sum0,
				/* byref */ sum1);
		}
		for (; i < n; ++i) {
			auto mmk = Set(di16, k[i]);

			auto source = LoadU(du8x32, p);
			p += bands;

			auto pix = BitCast(di16, PromoteTo(di32, source));

			sum0 = ReorderWidenMulAccumulate(di32, pix, mmk, sum0,
				/* byref */ sum1);
		}

		sum0 = RearrangeToOddPlusEven(sum0, sum1);

#if !(HWY_ARCH_X86 || HWY_ARCH_WASM || HWY_TARGET == HWY_EMU128)
		sum0 = Add(sum0, initial);
#endif

		/* The final 32->8 conversion.
		 */
		sum0 = ShiftRight<VIPS_INTERPOLATE_SHIFT>(sum0);

		auto demoted = DemoteTo(du8x32, sum0);
		StoreU(demoted, du8x32, q);

		X += hshrink;
	}
#endif
}

#if HWY_TARGET != HWY_SCALAR

/* The ushort path keeps one line in each 128-bit block, so it can do two lines
 * at once with 256-bit vectors.
 */
#undef USHORT_LINES
#if HWY_ARCH_X86 && HWY_TARGET <= HWY_AVX2
#define USHORT_LINES (2)
#else
#define USHORT_LINES (1)
#endif

constexpr FixedTag<int32_t, 4 * USHORT_LINES> dl32;
constexpr FixedTag<int16_t, 8 * USHORT_LINES> dl16;
constexpr FixedTag<uint8_t, 16 * USHORT_LINES> dl8;

using VL16 = Vec<decltype(dl16)>;

/* Load eight elements from each line and shuffle.
 *
 * There's no unsigned by signed 16-bit multiply-add, so flip the top bit to get
 * (element - 32768) as a signed value.
 */
static HWY_ATTR HWY_INLINE VL16
vips_reduceh_ushort_load(const int16_t *p, int32_t lskip, VL16 shuf)
{
	constexpr FixedTag<int16_t, 8> dblock;

#if USHORT_LINES == 2
	auto source = Combine(dl16,
		LoadU(dblock, p + lskip), LoadU(dblock, p));
#else
	auto source = LoadU(dblock, p);
#endif

	return TableLookupBytesOr0(Xor(source, Set(dl16, INT16_MIN)), shuf);
}

#endif /*HWY_TARGET != HWY_SCALAR*/

HWY_ATTR void
vips_reduceh_ushort_hwy(VipsPel *pout, VipsPel *pin,
	int32_t n, int32_t width, int32_t height, int32_t bands,
	int32_t qskip, int32_t pskip,
	int16_t *HWY_RESTRICT cs[VIPS_TRANSFORM_SCALE + 1],
	const int32_t *HWY_RESTRICT sum_cs, double X, double hshrink)
{
#if HWY_TARGET != HWY_SCALAR
	constexpr Rebind<uint16_t, decltype(dl32)> dout;
	constexpr Rebind<uint16_t, FixedTag<int32_t, 4>> dpel;

	/* We apply the mask in blocks of eight elements, so 8, 4, 2 or 2 points for
	 * 1, 2, 3 or 4 bands. The last block may be only partly used: we load it so
	 * that it ends with the last point and never read past the mask.
	 */
	const int32_t stride = bands == 3 ? 4 : bands;
	const int32_t points = 8 / stride;
	const int32_t last = (n - 1) / points * points;
	const int32_t last_skew = last * bands - (n * bands - 8);

	/* Shuffles to put pairs of points from the same band next to each other.
	 * Elements of the last block that aren't in the mask become zero.
	 */
	HWY_ALIGN uint8_t tbl[16];
	HWY_ALIGN uint8_t tbl_last[16];
	HWY_ALIGN uint8_t tbl_mask[16];
	for (int32_t i = 0; i < 16; ++i) {
		const int32_t band = i / 4 % stride;
		const int32_t point = i / 4 / stride * 2 + i / 2 % 2;
		const int32_t e = point * bands + band;
		const int32_t e_last = e + last_skew;

		tbl[i] = e * 2 + i % 2;
		tbl_last[i] = e_last < 8 ? e_last * 2 + i % 2 : 0x80;
		tbl_mask[i] = point * 2 + i % 2;
	}
	const auto shuf = BitCast(dl16, LoadDup128(dl8, tbl));
	const auto shuf_last = BitCast(dl16, LoadDup128(dl8, tbl_last));
	const auto shuf_mask = BitCast(dl16, LoadDup128(dl8, tbl_mask));

	const int32_t pl = pskip / (int32_t) sizeof(uint16_t);
	const int32_t ql = qskip / (int32_t) sizeof(uint16_t);

	/* Every line has the same masks and positions, so we work down the lines
	 * for each output pel.
	 */
	for (int32_t x = 0; x < width; ++x) {
		const int ix = (int) X;
		const int sx = X * VIPS_TRANSFORM_SCALE * 2;
		const int six = sx & (VIPS_TRANSFORM_SCALE * 2 - 1);
		const int tx = (six + 1) >> 1;
		const int16_t *k = cs[tx];

		/* Undo the flip, and round.
		 */
		const auto offset = Set(dl32,
			sum_cs[tx] * 32768 + (VIPS_INTERPOLATE_SCALE >> 1));

		auto *p0 = (int16_t *) pin + (int64_t) ix * bands;
		auto *q = (uint16_t *) pout + (int64_t) x * bands;

		for (int32_t y = 0; y < height; y += USHORT_LINES) {
			/* If there's no second line, do this one twice.
			 */
			const bool pair = USHORT_LINES == 2 && y + 1 < height;
			const int32_t p_next = pair ? pl : 0;
			const int32_t q_next = pair ? ql : 0;

			auto *p = p0;

			auto sum0 = Zero(dl32);
			auto sum1 = Zero(dl32); /* unused on x86 and Wasm */

			/* The masks are padded with zeros, so we can load whole blocks.
			 */
			int32_t i = 0;
			for (; i < last; i += points) {
				auto mmk = stride == 4
					? BitCast(dl16, Set(dl32, *(int32_t *) &k[i]))
					: TableLookupBytes(LoadDup128(dl16, &k[i]), shuf_mask);

				auto pix = vips_reduceh_ushort_load(p, p_next, shuf);
				p += points * bands;

				sum0 = ReorderWidenMulAccumulate(dl32, pix, mmk, sum0,
					/* byref */ sum1);
			}

			auto mmk = TableLookupBytes(LoadDup128(dl16, &k[i]), shuf_mask);

			auto pix = vips_reduceh_ushort_load(p - last_skew, p_next, shuf_last);

			sum0 = ReorderWidenMulAccumulate(dl32, pix, mmk, sum0,
				/* byref */ sum1);

			sum0 = RearrangeToOddPlusEven(sum0, sum1);

			/* One and two band images have several sums for each band.
			 */
			if (bands <= 2)
				sum0 = Add(sum0, Shuffle1032(sum0));
			if (bands == 1)
				sum0 = Add(sum0, Shuffle2301(sum0));

			/* The final 32->16 conversion.
			 */
			sum0 = ShiftRight<VIPS_INTERPOLATE_SHIFT>(Add(sum0, offset));

			auto demoted = DemoteTo(dout, sum0);

			if ((width - x) * bands >= 4) {
#if USHORT_LINES == 2
				StoreU(LowerHalf(dpel, demoted), dpel, q);
				StoreU(UpperHalf(dpel, demoted), dpel, q + q_next);
#else
				StoreU(demoted, dpel, q);
#endif
			}
			else {
				/* Don't write past the end of the line.
				 */
				HWY_ALIGN uint16_t t[4 * USHORT_LINES];

				Store(demoted, dout, t);
				for (int32_t z = 0; z < bands; ++z) {
					q[z] = t[z];
					q[z + q_next] = t[z + 4 * (USHORT_LINES - 1)];
				}
			}

			p0 += pl * USHORT_LINES;
			q += ql * USHORT_LINES;
		}

		X += hshrink;
	}
#endif
}

} /*namespace HWY_NAMESPACE*/

#if HWY_ONCE
HWY_EXPORT(vips_reduceh_uchar_hwy);
HWY_EXPORT(vips_reduceh_ushort_hwy);

void
vips_reduceh_uchar_hwy(VipsPel *pout, VipsPel *pin,
	int n, int width, int bands,
	short *restrict cs[VIPS_TRANSFORM_SCALE + 1],
	double X, double hshrink)
{
	/* clang-format off */
	HWY_DYNAMIC_DISPATCH(vips_reduceh_uchar_hwy)(pout, pin,
		n, width, bands, cs, X, hshrink);
	/* clang-format on */
}

void
vips_reduceh_ushort_hwy(VipsPel *pout, VipsPel *pin,
	int n, int width, int height, int bands, int qskip, int pskip,
	short *restrict cs[VIPS_TRANSFORM_SCALE + 1],
	const int *restrict sum_cs, double X, double hshrink)
{
	/* clang-format off */
	HWY_DYNAMIC_DISPATCH(vips_reduceh_ushort_hwy)(pout, pin,
		n, width, height, bands, qskip, pskip, cs, sum_cs, X, hshrink);
	/* clang-format on */
}
#endif /*HWY_ONCE*/

#endif /*HAVE_HWY*/
