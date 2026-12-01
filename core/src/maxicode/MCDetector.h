/*
* Copyright 2026 Diode Computers, Inc.
*/
// SPDX-License-Identifier: Apache-2.0

#pragma once

#include "DetectorResult.h"

#include <vector>

namespace ZXing {

class BitMatrix;

namespace MaxiCode {

/**
* Finds MaxiCode symbols anywhere in the image by their bullseye, at any rotation, scale and moderate tilt,
* and samples each one's hexagonal grid into the 30x33 matrix the decoder reads.
*/
std::vector<DetectorResult> Detect(const BitMatrix& image, bool tryHarder, int maxSymbols);

} // MaxiCode
} // ZXing
