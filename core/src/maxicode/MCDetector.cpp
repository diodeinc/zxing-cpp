/*
* Copyright 2026 Diode Computers, Inc.
*/
// SPDX-License-Identifier: Apache-2.0

#include "MCDetector.h"

#include "BitMatrix.h"
#include "DecoderResult.h"
#include "MCBitMatrixParser.h"
#include "MCDecoder.h"
#include "Pattern.h"
#include "Point.h"
#include "Quadrilateral.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>
#include <optional>
#include <vector>

namespace ZXing::MaxiCode {

// The symbol in module units, one module being the distance between neighbouring hexagon centres in a row:
// rows are sqrt(3)/2 apart, odd rows sit half a module to the right, and the bullseye is centred where row 16,
// column 14 would be. The centre line of its outer ring has a radius of 4.108 modules, and its six ring edges
// cross a line through the centre at 0.58, 1.36, 2.15, 2.93, 3.72 and 4.5.
constexpr double ROW_PITCH = 0.8660254;
constexpr double OUTER_RING = 4.108;

static PointF ModuleCentre(int row, int col)
{
	return {col + 0.5 * (row & 1) - 14, (row - 16) * ROW_PITCH};
}

// The modules around the bullseye that are the same in every symbol, which give its orientation.
struct FixedModule
{
	int row, col;
	bool dark;
};
static constexpr FixedModule ORIENTATION[] = {
	{9, 10, true},   {9, 11, true},  {9, 17, false},  {10, 11, true},  {10, 17, false}, {10, 18, false},
	{15, 7, true},   {16, 7, false}, {16, 8, true},   {16, 20, true},  {16, 21, false}, {17, 20, true},
	{22, 10, true},  {22, 11, false}, {22, 17, true}, {23, 10, true},  {23, 16, false}, {23, 17, true},
};

// Maps module coordinates relative to the bullseye centre to image pixels: an affine model of the symbol,
// which holds for a label seen roughly face on.
struct Transform
{
	PointF centre;
	double a = 0, b = 0, c = 0, d = 0;

	PointF operator()(PointF q) const { return {centre.x + a * q.x + b * q.y, centre.y + c * q.x + d * q.y}; }

	Transform rotated(double theta, double scale) const
	{
		double cs = std::cos(theta) * scale, sn = std::sin(theta) * scale;
		return {centre, a * cs + b * sn, -a * sn + b * cs, c * cs + d * sn, -c * sn + d * cs};
	}
};

// A row crossing the bullseye through its centre disc: five rings of even width either side of the wider disc.
static bool IsBullseyeRow(const PatternView& view)
{
	double unit = view.sum() / 9.0;
	for (int i : {0, 1, 2, 3, 6, 7, 8, 9}) {
		double pair = view[i] + view[i + 1];
		if (pair < 0.95 * unit || pair > 2.4 * unit)
			return false;
	}
	return view[5] >= 0.5 * unit && view[5] <= 2.3 * unit;
}

// Distance along a ray from inside the bullseye's centre disc to the centre line of its outer ring, or 0 when
// the ray does not cross the six ring edges evenly.
static double OuterRingAlong(const BitMatrix& image, PointF centre, PointF dir, double maxDist)
{
	if (image.get(centre))
		return 0;
	std::array<double, 6> edges{};
	int n = 0;
	bool dark = false;
	for (double t = 0.5; t < maxDist && n < 6; t += 0.5) {
		PointF p = centre + t * dir;
		if (!image.isIn(p))
			return 0;
		if (image.get(p) != dark) {
			edges[n++] = t - 0.25;
			dark = !dark;
		}
	}
	if (n < 6)
		return 0;
	// a dark ring and the white gap next to it span the same width everywhere, however far the ink spreads, so a
	// ring the binarizer merged away or a data dot past the rings shows as an uneven pair; printers draw the white
	// centre disc between about 0.5 and 1.8 steps wide
	double step = (edges[5] - edges[0]) / 5;
	if (edges[0] < 0.45 * step || edges[0] > 1.8 * step)
		return 0;
	for (int i = 0; i < 4; ++i)
		if (double pair = edges[i + 2] - edges[i]; pair < 1.5 * step || pair > 2.5 * step)
			return 0;
	return (edges[4] + edges[5]) / 2;
}

static std::vector<PointF> FindBullseyeCandidates(const BitMatrix& image, bool tryHarder)
{
	std::vector<PointF> res;
	std::vector<double> sizes, offsets;
	PatternRow row;
	// a bullseye spans enough rows of a large image to be found on every other one
	int skip = tryHarder || image.height() < 600 ? 1 : 2;
	for (int y = 0; y < image.height(); y += skip) {
		GetPatternRow(image, y, row, false);
		if (Size(row) < 12)
			continue;
		for (auto window = PatternView(row).subView(0, 11); window.isValid(); window.skipPair()) {
			if (!IsBullseyeRow(window))
				continue;
			PointF p(window.pixelsInFront() + window.sum(5) + window[5] / 2.0, y + 0.5);
			// a row of evenly spaced data dots can pass for the rings: the bullseye must also be there vertically
			double range = window.sum() * 2;
			std::array<double, 4> ring;
			int at = 0;
			for (PointF dir : {PointF(1, 0), PointF(-1, 0), PointF(0, 1), PointF(0, -1)})
				ring[at++] = OuterRingAlong(image, p, dir, range);
			// a data dot touching the outer ring can hide it in one direction
			if (std::ranges::count(ring, 0.0) > 1)
				continue;
			// rows further down the same bullseye cross it again: keep the crossing nearest its centre, where the
			// outer ring is as far away on either side
			auto asymmetry = [](double a, double b) { return a && b ? std::abs(a - b) : std::max(a, b); };
			double offCentre = asymmetry(ring[0], ring[1]) + asymmetry(ring[2], ring[3]);
			int known = 0;
			while (known < Size(res) && distance(p, res[known]) >= sizes[known] / 2)
				++known;
			if (known == Size(res)) {
				res.push_back(p);
				sizes.push_back(window.sum());
				offsets.push_back(offCentre);
			} else if (offCentre < offsets[known]) {
				res[known] = p;
				offsets[known] = offCentre;
			}
		}
	}
	return res;
}

// Solves the NxN system m * x = v, with v as the last column, in place by Gaussian elimination.
template <int N>
static bool Solve(std::array<std::array<double, N + 1>, N>& m)
{
	for (int col = 0; col < N; ++col) {
		int pivot = col;
		for (int r = col + 1; r < N; ++r)
			if (std::abs(m[r][col]) > std::abs(m[pivot][col]))
				pivot = r;
		if (std::abs(m[pivot][col]) < 1e-12)
			return false;
		std::swap(m[col], m[pivot]);
		for (int r = 0; r < N; ++r)
			if (r != col) {
				double f = m[r][col] / m[col][col];
				for (int k = col; k <= N; ++k)
					m[r][k] -= f * m[col][k];
			}
	}
	for (int r = 0; r < N; ++r)
		m[r][N] /= m[r][r];
	return true;
}

// Fits an ellipse to points around `origin` and returns the transform taking the unit circle onto it.
static std::optional<Transform> FitEllipse(PointF origin, const std::vector<PointF>& points)
{
	if (Size(points) < 8)
		return {};
	// a x² + b xy + c y² + d x + e y = 1, least squares
	std::array<std::array<double, 6>, 5> m{};
	for (auto p : points) {
		std::array<double, 5> row = {p.x * p.x, p.x * p.y, p.y * p.y, p.x, p.y};
		for (int i = 0; i < 5; ++i) {
			for (int j = 0; j < 5; ++j)
				m[i][j] += row[i] * row[j];
			m[i][5] += row[i];
		}
	}
	if (!Solve<5>(m))
		return {};
	double a = m[0][5], b = m[1][5] / 2, c = m[2][5], d = m[3][5], e = m[4][5];
	double det = a * c - b * b;
	if (det <= 0)
		return {};
	// centre: [a b; b c] p0 = -[d e] / 2; then q^T M q = 1 + p0^T M p0 for q = p - p0
	double x0 = (-d / 2 * c + e / 2 * b) / det, y0 = (-e / 2 * a + d / 2 * b) / det;
	double k = 1 + a * x0 * x0 + 2 * b * x0 * y0 + c * y0 * y0;
	if (k <= 0)
		return {};
	a /= k, b /= k, c /= k;
	// A = M^(-1/2), from the eigen decomposition of M
	double mean = (a + c) / 2, root = std::sqrt((a - c) * (a - c) / 4 + b * b);
	double l1 = mean + root, l2 = mean - root;
	if (l2 <= 0)
		return {};
	double phi = std::atan2(2 * b, a - c) / 2, cs = std::cos(phi), sn = std::sin(phi);
	double r1 = 1 / std::sqrt(l1), r2 = 1 / std::sqrt(l2);
	return Transform{origin + PointF(x0, y0), r1 * cs * cs + r2 * sn * sn, (r1 - r2) * cs * sn, (r1 - r2) * cs * sn,
					 r1 * sn * sn + r2 * cs * cs};
}

// A row can cross the bullseye off its centre: moves to the middle of the white centre disc, across and down.
static std::optional<PointF> Recentre(const BitMatrix& image, PointF centre, double maxRadius)
{
	auto toEdge = [&](PointF p, PointF dir) {
		for (double t = 0.5; t < maxRadius; t += 0.5)
			if (!image.isIn(p + t * dir) || image.get(p + t * dir))
				return t - 0.25;
		return 0.0;
	};
	for (int pass = 0; pass < 3; ++pass)
		for (PointF dir : {PointF(1, 0), PointF(0, 1)}) {
			if (image.get(centre))
				return {};
			centre += (toEdge(centre, dir) - toEdge(centre, -1 * dir)) / 2 * dir;
		}
	return centre;
}

// The bullseye's outer ring as a transform from module units, centred on the bullseye but not yet oriented.
static std::optional<Transform> LocateBullseye(const BitMatrix& image, PointF centre, double maxRadius)
{
	auto recentred = Recentre(image, centre, maxRadius);
	if (!recentred)
		return {};
	centre = *recentred;
	constexpr int RAYS = 64;
	std::optional<Transform> fit;
	for (int pass = 0; pass < 2; ++pass) {
		std::vector<PointF> points;
		for (int i = 0; i < RAYS; ++i) {
			double angle = i * 2 * std::numbers::pi / RAYS;
			PointF dir(std::cos(angle), std::sin(angle));
			if (double r = OuterRingAlong(image, centre, dir, maxRadius))
				points.push_back(r * dir);
		}
		// the outer ring of a real bullseye is seen along most rays; a cluster of data dots or text only along a few
		if (Size(points) < RAYS / 2)
			return {};
		fit = FitEllipse(centre, points);
		if (!fit)
			return {};
		// drop the quarter of the points furthest off the ellipse (a dot touching the ring, a scratch) and refit
		auto inverse = [&](PointF p) {
			double det = fit->a * fit->d - fit->b * fit->c;
			p = p + centre - fit->centre;
			return std::abs(length(PointF((fit->d * p.x - fit->b * p.y) / det, (-fit->c * p.x + fit->a * p.y) / det)) - 1);
		};
		std::ranges::sort(points, {}, inverse);
		points.resize(Size(points) * 3 / 4);
		fit = FitEllipse(centre, points);
		if (!fit || !image.isIn(fit->centre))
			return {};
		centre = fit->centre;
	}
	double scale = 1 / OUTER_RING;
	return Transform{fit->centre, fit->a * scale, fit->b * scale, fit->c * scale, fit->d * scale};
}

static int OrientationScore(const BitMatrix& image, const Transform& t)
{
	int score = 0;
	for (auto m : ORIENTATION) {
		auto p = t(ModuleCentre(m.row, m.col));
		score += image.isIn(p) && image.get(p) == m.dark;
	}
	return score;
}

// The rotation and scale that best match the orientation modules: the mean of the best scoring ones. Printers
// differ in how large they draw the bullseye against the grid, so its size only bounds the scale.
static std::optional<Transform> Orient(const BitMatrix& image, const Transform& bullseye)
{
	constexpr int STEPS = 360;
	int best = 0;
	PointF angles;
	double scales = 0;
	int count = 0;
	for (double scale = 0.85; scale <= 1.2; scale += 0.01)
		for (int i = 0; i < STEPS; ++i) {
			double theta = i * 2 * std::numbers::pi / STEPS;
			int score = OrientationScore(image, bullseye.rotated(theta, scale));
			if (score > best)
				best = score, angles = {}, scales = 0, count = 0;
			if (score == best) {
				angles += PointF(std::cos(theta), std::sin(theta));
				scales += scale, ++count;
			}
		}
	if (best < Size(ORIENTATION) - 2 || length(angles) < count / 2.0)
		return {};
	return bullseye.rotated(std::atan2(angles.y, angles.x), scales / count);
}

// A quadratic map from module coordinates to pixels, which follows a label that is bowed or seen at an angle.
struct Grid
{
	std::array<double, 6> x{}, y{};

	explicit Grid(const Transform& t) : x{t.centre.x, t.a, t.b, 0, 0, 0}, y{t.centre.y, t.c, t.d, 0, 0, 0} {}

	static std::array<double, 6> Basis(PointF q) { return {1, q.x, q.y, q.x * q.x, q.x * q.y, q.y * q.y}; }

	PointF operator()(PointF q) const
	{
		auto b = Basis(q);
		PointF p;
		for (int i = 0; i < 6; ++i)
			p += PointF(x[i] * b[i], y[i] * b[i]);
		return p;
	}
};

// The centre of the dark pixels within `radius` of p, when they cover enough of it to be a module.
static std::optional<PointF> DarkCentroid(const BitMatrix& image, PointF p, double radius)
{
	PointF sum;
	int dark = 0, total = 0, r = static_cast<int>(std::ceil(radius));
	for (int dy = -r; dy <= r; ++dy)
		for (int dx = -r; dx <= r; ++dx) {
			if (dx * dx + dy * dy > radius * radius)
				continue;
			PointI q(static_cast<int>(p.x) + dx, static_cast<int>(p.y) + dy);
			if (!image.isIn(q))
				return {};
			++total;
			if (image.get(q))
				sum += PointF(q) + PointF(0.5, 0.5), ++dark;
		}
	if (dark == 0 || dark < total / 3)
		return {};
	return (1.0 / dark) * sum;
}

// Fits the grid to where the dark modules actually are, growing outwards from the bullseye so that each pass
// starts from a grid already close to the modules it adds.
static Grid Refine(const BitMatrix& image, Grid grid, double moduleSize)
{
	for (double reach : {9.0, 12.0, 16.0, 40.0}) {
		std::array<std::array<double, 7>, 6> mx{}, my{};
		int n = 0;
		for (int row = 0; row < BitMatrixParser::MATRIX_HEIGHT; ++row)
			for (int col = 0; col < BitMatrixParser::MATRIX_WIDTH; ++col) {
				auto q = ModuleCentre(row, col);
				if (length(q) < 5.5 || length(q) > reach)
					continue;
				auto centre = DarkCentroid(image, grid(q), 0.45 * moduleSize);
				if (!centre)
					continue;
				auto b = Grid::Basis(q);
				for (int i = 0; i < 6; ++i) {
					for (int j = 0; j < 6; ++j)
						mx[i][j] += b[i] * b[j], my[i][j] += b[i] * b[j];
					mx[i][6] += b[i] * centre->x, my[i][6] += b[i] * centre->y;
				}
				++n;
			}
		if (n < 30 || !Solve<6>(mx) || !Solve<6>(my))
			break;
		for (int i = 0; i < 6; ++i)
			grid.x[i] = mx[i][6], grid.y[i] = my[i][6];
	}
	return grid;
}

static BitMatrix SampleGrid(const BitMatrix& image, const Grid& grid)
{
	BitMatrix bits(BitMatrixParser::MATRIX_WIDTH, BitMatrixParser::MATRIX_HEIGHT);
	for (int y = 0; y < BitMatrixParser::MATRIX_HEIGHT; ++y)
		for (int x = 0; x < BitMatrixParser::MATRIX_WIDTH; ++x) {
			auto p = grid(ModuleCentre(y, x));
			if (!image.isIn(p))
				return {};
			if (image.get(p))
				bits.set(x, y);
		}
	return bits;
}

static QuadrilateralI Outline(const Grid& grid)
{
	double top = -16 * ROW_PITCH - 0.5, bottom = 16 * ROW_PITCH + 0.5;
	auto corner = [&](double x, double y) { return PointI(grid({x, y}) + PointF(0.5, 0.5)); };
	return {corner(-14.5, top), corner(16, top), corner(16, bottom), corner(-14.5, bottom)};
}

// The affine model is fitted to the bullseye alone, so small errors in its scale and rotation grow towards the
// symbol's edges, and it cannot follow a bowed label. Tries the nearest corrections, each as fitted to the
// modules and as is, until the error correction accepts the sampled grid.
static DetectorResult SampleSymbol(const BitMatrix& image, const Transform& oriented)
{
	double moduleSize = std::sqrt(std::abs(oriented.a * oriented.d - oriented.b * oriented.c));
	for (double scale : {1.0, 0.98, 1.02, 0.96, 1.04})
		for (double degrees : {0.0, -0.75, 0.75, -1.5, 1.5}) {
			Grid affine(oriented.rotated(degrees * std::numbers::pi / 180, scale));
			for (const auto& grid : {Refine(image, affine, moduleSize), affine}) {
				auto bits = SampleGrid(image, grid);
				if (!bits.empty() && Decode(bits).isValid())
					return {std::move(bits), Outline(grid)};
			}
		}
	return {};
}

std::vector<DetectorResult> Detect(const BitMatrix& image, bool tryHarder, int maxSymbols)
{
	std::vector<DetectorResult> res;
	for (auto candidate : FindBullseyeCandidates(image, tryHarder)) {
		auto bullseye = LocateBullseye(image, candidate, std::max(image.width(), image.height()) / 2.0);
		auto oriented = bullseye ? Orient(image, *bullseye) : std::nullopt;
		if (!oriented)
			continue;
		if (auto symbol = SampleSymbol(image, *oriented); symbol.isValid()) {
			res.push_back(std::move(symbol));
			if (maxSymbols > 0 && Size(res) >= maxSymbols)
				break;
		}
	}
	return res;
}

} // namespace ZXing::MaxiCode
