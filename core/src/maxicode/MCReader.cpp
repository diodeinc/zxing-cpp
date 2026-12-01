/*
* Copyright 2016 Nu-book Inc.
* Copyright 2016 ZXing authors
*/
// SPDX-License-Identifier: Apache-2.0

#include "MCReader.h"

#include "BinaryBitmap.h"
#include "BitMatrix.h"
#include "DecoderResult.h"
#include "DetectorResult.h"
#include "MCBitMatrixParser.h"
#include "MCDecoder.h"
#include "MCDetector.h"
#include "ReaderOptions.h"
#include "BarcodeData.h"

namespace ZXing::MaxiCode {

/**
* This method detects a code in a "pure" image -- that is, pure monochrome image
* which contains only an unrotated, unskewed, image of a code, with some white border
* around it. This is a specialized method that works exceptionally fast in this special
* case.
*/
static DetectorResult ExtractPureBits(const BitMatrix& image)
{
	int left, top, width, height;
	if (!image.findBoundingBox(left, top, width, height, BitMatrixParser::MATRIX_WIDTH))
		return {};

	// Now just read off the bits
	BitMatrix bits(BitMatrixParser::MATRIX_WIDTH, BitMatrixParser::MATRIX_HEIGHT);
	for (int y = 0; y < BitMatrixParser::MATRIX_HEIGHT; y++) {
		int iy = top + (y * height + height / 2) / BitMatrixParser::MATRIX_HEIGHT;
		for (int x = 0; x < BitMatrixParser::MATRIX_WIDTH; x++) {
			int ix = left + (x * width + width / 2 + (y & 0x01) *  width / 2) / BitMatrixParser::MATRIX_WIDTH;
			if (image.get(ix, iy)) {
				bits.set(x, y);
			}
		}
	}

	return {std::move(bits), Rectangle<PointI>(left, top, width, height)};
}

BarcodesData Reader::read(const BinaryBitmap& image, int maxSymbols) const
{
	auto binImg = image.getBitMatrix();
	if (binImg == nullptr)
		return {};

	std::vector<DetectorResult> detRess;
	if (_opts.isPure()) {
		if (auto detRes = ExtractPureBits(*binImg); detRes.isValid())
			detRess.push_back(std::move(detRes));
	} else {
		detRess = Detect(*binImg, _opts.tryHarder(), maxSymbols);
	}

	BarcodesData res;
	for (auto&& detRes : detRess) {
		DecoderResult decRes = Decode(detRes.bits());
		if (decRes.isValid())
			res.emplace_back(MatrixBarcode(std::move(decRes), std::move(detRes), BarcodeFormat::MaxiCode));
	}
	return res;
}

} // namespace ZXing::MaxiCode
