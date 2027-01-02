use crate::config::{LocalRegressionConfig, PredictionMethod};
use crate::error::LocfitError;
use crate::kernel;
use crate::wls;

#[derive(Clone, Debug)]
struct Point {
    x: f64,
    y: f64,
    weight: f64,
}

/// Fitted one-dimensional local polynomial regression model.
///
/// The model stores validated finite observations and prior weights. Direct
/// prediction selects a nearest-neighbor bandwidth, applies the configured
/// kernel and prior weights, and returns the local polynomial intercept.
/// With [`PredictionMethod::LocfitHermiteApprox`], the model instead caches
/// fitted values and slopes on an adaptive grid, interpolates between grid
/// points, and uses weighted-quadratic extrapolation outside the grid.
#[derive(Clone, Debug)]
pub struct LocalFit {
    points: Vec<Point>,
    config: LocalRegressionConfig,
    evaluation_points: Option<Vec<EvaluationPoint>>,
    boundary_curvature: Option<f64>,
}

impl LocalFit {
    /// Validate and store finite training data for local regression.
    ///
    /// Non-finite `x`, `y`, or weight values are omitted. Weights must be
    /// finite and strictly positive to be usable.
    pub fn fit(
        x: &[f64],
        y: &[f64],
        weights: Option<&[f64]>,
        config: LocalRegressionConfig,
    ) -> Result<Self, LocfitError> {
        config.validate()?;

        if x.len() != y.len() || weights.is_some_and(|w| w.len() != x.len()) {
            return Err(LocfitError::LengthMismatch {
                x: x.len(),
                y: y.len(),
                weights: weights.map(<[f64]>::len),
            });
        }
        if x.is_empty() {
            return Err(LocfitError::EmptyInput);
        }

        let mut points = Vec::with_capacity(x.len());
        for index in 0..x.len() {
            let weight = weights.map_or(1.0, |w| w[index]);
            if x[index].is_finite() && y[index].is_finite() && weight.is_finite() && weight > 0.0 {
                points.push(Point {
                    x: x[index],
                    y: y[index],
                    weight,
                });
            }
        }

        let required = config.min_points.max(1);
        if points.len() < required {
            return Err(LocfitError::NotEnoughFinitePoints {
                required,
                actual: points.len(),
            });
        }

        let mut fit = Self {
            points,
            config,
            evaluation_points: None,
            boundary_curvature: None,
        };
        fit.evaluation_points = fit.build_evaluation_points()?;
        fit.boundary_curvature = fit.global_quadratic_curvature();

        Ok(fit)
    }

    /// Predict a single response value at `x0`.
    pub fn predict_one(&self, x0: f64) -> Result<f64, LocfitError> {
        match self.config.prediction_method {
            PredictionMethod::Direct => self
                .predict_one_with_derivative(x0)
                .map(|prediction| prediction.0),
            PredictionMethod::LocfitHermiteApprox => self.predict_one_interpolated(x0),
        }
    }

    /// Predict a response value and local slope at `x0`.
    ///
    /// The returned tuple is `(fitted_value, local_slope)` from the direct
    /// local polynomial at `x0`. The slope is the first-order coefficient of the
    /// centered local polynomial and is exposed to support R `locfit`
    /// compatibility work, where prediction interpolation uses both fit-point
    /// values and slopes.
    pub fn predict_one_with_derivative(&self, x0: f64) -> Result<(f64, f64), LocfitError> {
        self.predict_direct_with_derivative(x0)
    }

    fn predict_direct_with_derivative(&self, x0: f64) -> Result<(f64, f64), LocfitError> {
        if !x0.is_finite() {
            return Err(LocfitError::InvalidInput(
                "prediction point must be finite".to_string(),
            ));
        }

        let mut distances: Vec<_> = self.points.iter().map(|p| (p.x - x0).abs()).collect();
        let max_degree = self.config.degree.min(self.points.len().saturating_sub(1));
        self.predict_polynomial_with_downgrade(x0, &mut distances, max_degree)
    }

    /// Predict response values for each query point in `xs`.
    pub fn predict(&self, xs: &[f64]) -> Result<Vec<f64>, LocfitError> {
        xs.iter().map(|&x| self.predict_one(x)).collect()
    }

    fn predict_one_interpolated(&self, x0: f64) -> Result<f64, LocfitError> {
        if !x0.is_finite() {
            return Err(LocfitError::InvalidInput(
                "prediction point must be finite".to_string(),
            ));
        }

        let Some(evaluation_points) = &self.evaluation_points else {
            return self
                .predict_direct_with_derivative(x0)
                .map(|prediction| prediction.0);
        };
        if evaluation_points.len() < 2 {
            return self
                .predict_direct_with_derivative(x0)
                .map(|prediction| prediction.0);
        }

        let upper_index = evaluation_points.partition_point(|point| point.x <= x0);
        if upper_index == 0 {
            if let Some(curvature) = self.boundary_curvature {
                return Ok(quadratic_boundary_extrapolation(
                    x0,
                    evaluation_points[0],
                    curvature,
                ));
            }
        } else if upper_index >= evaluation_points.len() {
            if let Some(curvature) = self.boundary_curvature {
                return Ok(quadratic_boundary_extrapolation(
                    x0,
                    evaluation_points[evaluation_points.len() - 1],
                    curvature,
                ));
            }
        }

        let left_index = if upper_index == 0 {
            0
        } else if upper_index >= evaluation_points.len() {
            evaluation_points.len() - 2
        } else {
            upper_index - 1
        };

        let left = evaluation_points[left_index];
        let right = evaluation_points[left_index + 1];
        Ok(cubic_hermite(x0, left, right))
    }

    fn build_evaluation_points(&self) -> Result<Option<Vec<EvaluationPoint>>, LocfitError> {
        if self.config.prediction_method != PredictionMethod::LocfitHermiteApprox {
            return Ok(None);
        }

        let Some((min_x, max_x)) = self.x_range() else {
            return Ok(None);
        };
        if min_x == max_x {
            return Ok(None);
        }

        let xs = locfit_like_evaluation_xs(&self.points, min_x, max_x, self.config.alpha)?;

        let mut evaluation_points = Vec::with_capacity(xs.len());
        for x in xs {
            let (value, slope) = self.predict_direct_with_derivative(x)?;
            evaluation_points.push(EvaluationPoint { x, value, slope });
        }
        evaluation_points.sort_by(|a, b| a.x.total_cmp(&b.x));
        evaluation_points.dedup_by(|a, b| a.x == b.x);

        if evaluation_points.len() < 2 {
            Ok(None)
        } else {
            Ok(Some(evaluation_points))
        }
    }

    fn x_range(&self) -> Option<(f64, f64)> {
        let mut values = self.points.iter().map(|point| point.x);
        let first = values.next()?;
        let mut min_x = first;
        let mut max_x = first;
        for x in values {
            min_x = min_x.min(x);
            max_x = max_x.max(x);
        }
        Some((min_x, max_x))
    }

    fn global_quadratic_curvature(&self) -> Option<f64> {
        if self.config.prediction_method != PredictionMethod::LocfitHermiteApprox
            || self.config.degree < 2
            || self.points.len() < 3
        {
            return None;
        }

        let weight_sum = self.points.iter().map(|point| point.weight).sum::<f64>();
        if weight_sum <= 0.0 {
            return None;
        }
        let center = self
            .points
            .iter()
            .map(|point| point.weight * point.x)
            .sum::<f64>()
            / weight_sum;
        let z: Vec<_> = self.points.iter().map(|point| point.x - center).collect();
        let y: Vec<_> = self.points.iter().map(|point| point.y).collect();
        let weights: Vec<_> = self.points.iter().map(|point| point.weight).collect();
        let coefficients =
            quadratic_coefficients(&z, &y, &weights, QuadraticDesign::CenteredGlobal)?;
        Some(coefficients[2])
    }

    fn predict_polynomial_with_downgrade(
        &self,
        x0: f64,
        distances: &mut [f64],
        mut degree: usize,
    ) -> Result<(f64, f64), LocfitError> {
        loop {
            match self.predict_polynomial_for_degree(x0, distances, degree) {
                Ok(value) => return Ok(value),
                Err(LocfitError::SingularFit)
                    if self.config.allow_degree_downgrade && degree > 0 =>
                {
                    degree -= 1;
                }
                Err(error) => return Err(error),
            }
        }
    }

    fn predict_polynomial_for_degree(
        &self,
        x0: f64,
        distances: &mut [f64],
        degree: usize,
    ) -> Result<(f64, f64), LocfitError> {
        let n = self.points.len();
        let min_neighbors = self.minimum_neighbors_for_prediction(degree, n);
        // Black-box locfit probes show nearest-neighbor bandwidths using the
        // floor of alpha * n; boundary points at exactly the bandwidth carry
        // zero tricube weight and are then handled by singular-fit downgrade.
        let alpha_neighbors = (self.config.alpha * n as f64).floor() as usize;
        let k = alpha_neighbors.clamp(min_neighbors, n);
        let bandwidth = select_bandwidth(distances, k);

        if bandwidth == 0.0 {
            if degree == 0 {
                return self.zero_distance_weighted_mean(x0);
            }
            return Err(LocfitError::SingularFit);
        }

        let mut z = Vec::with_capacity(k);
        let mut y = Vec::with_capacity(k);
        let mut weights = Vec::with_capacity(k);
        let inverse_bandwidth = 1.0 / bandwidth;

        // Only the bandwidth depends on distance order. Scan the original
        // observations for R's reduction order. Exclude boundary ties before
        // multiplying by the reciprocal can round their scaled distance below 1.
        for point in &self.points {
            let distance = (point.x - x0).abs();
            if distance >= bandwidth {
                continue;
            }
            let scaled_distance = if inverse_bandwidth.is_finite() {
                distance * inverse_bandwidth
            } else {
                // Preserve finite ratios for subnormal bandwidths whose
                // reciprocal overflows.
                distance / bandwidth
            };
            let kernel_weight = kernel::evaluate(self.config.kernel, scaled_distance);
            let combined_weight = point.weight * kernel_weight;
            if combined_weight > 0.0 && combined_weight.is_finite() {
                z.push(point.x - x0);
                y.push(point.y);
                weights.push(combined_weight);
            }
        }

        if degree == 2 && self.config.prediction_method == PredictionMethod::LocfitHermiteApprox {
            if let Some(coefficients) =
                quadratic_coefficients(&z, &y, &weights, QuadraticDesign::Local)
            {
                return Ok((coefficients[0], coefficients[1]));
            }
            return Err(LocfitError::SingularFit);
        }

        if weights.len() < degree + 1 {
            return Err(LocfitError::SingularFit);
        }

        // Keep the pivot test independent of predictor and weight units. In
        // particular, the fourth moment of small offsets can look singular.
        let scale = if degree > 0 { normalize(&mut z) } else { 1.0 };
        normalize(&mut weights);
        let coefficients = wls::weighted_polynomial_coefficients(&z, &y, &weights, degree)?;
        Ok((coefficients[0], coefficients[1] / scale))
    }

    fn minimum_neighbors_for_prediction(&self, degree: usize, n: usize) -> usize {
        if self.config.prediction_method == PredictionMethod::LocfitHermiteApprox {
            // The R-style path allows the nominal bandwidth to contain fewer
            // non-zero-weight points than the requested degree needs; the
            // downgrade loop then reproduces locfit's small-fit edge behavior.
            1
        } else {
            self.config.min_points.max(degree + 1).min(n)
        }
    }

    fn zero_distance_weighted_mean(&self, x0: f64) -> Result<(f64, f64), LocfitError> {
        let tied = self.points.iter().filter(|point| point.x == x0);
        let mut weight_sum = 0.0;
        let mut weighted_y_sum = 0.0;
        let mut underflow = false;
        for point in tied.clone() {
            let product = point.weight * point.y;
            underflow |= point.y != 0.0 && product.abs() < f64::MIN_POSITIVE;
            weight_sum += point.weight;
            weighted_y_sum += product;
        }

        if weight_sum <= 0.0 {
            return Err(LocfitError::SingularFit);
        }
        let mean = weighted_y_sum / weight_sum;
        if weight_sum.is_normal() && mean.is_finite() && !underflow {
            return Ok((mean, 0.0));
        }

        // Scale the weights and their products separately. A very small
        // weight can still make a significant contribution for a large y.
        let largest = tied.clone().map(|p| p.weight).fold(0.0, f64::max);
        let terms = tied.map(|p| {
            let weight = p.weight / largest;
            let product = p.weight * p.y;
            let term = if !weight.is_normal() && product.is_normal() {
                product / largest
            } else {
                weight * p.y
            };
            (weight, term)
        });
        let scale = terms.clone().map(|(_, t)| t.abs()).fold(0.0, f64::max);
        if scale == 0.0 {
            return Ok((0.0, 0.0));
        }
        let (mut total, mut sum) = (0.0, 0.0);
        for (weight, term) in terms {
            total += weight;
            sum += term / scale;
        }
        Ok((sum / total * scale, 0.0))
    }
}

/// Divide by the largest magnitude, retaining observation order.
fn normalize(values: &mut [f64]) -> f64 {
    let scale = values.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    if scale == 0.0 || !scale.is_finite() {
        return 1.0;
    }
    let inverse = 1.0 / scale;
    if inverse.is_finite() {
        values.iter_mut().for_each(|v| *v *= inverse);
    } else {
        values.iter_mut().for_each(|v| *v /= scale);
    }
    scale
}

fn select_bandwidth(distances: &mut [f64], neighbors: usize) -> f64 {
    let (_, cutoff, _) = distances.select_nth_unstable_by(neighbors - 1, f64::total_cmp);
    *cutoff
}

#[derive(Clone, Copy, Debug)]
struct EvaluationPoint {
    x: f64,
    value: f64,
    slope: f64,
}

/// R's default rbox precision is 0.8: split a cell whose width exceeds
/// 0.8 times the smaller bandwidth at its corners. Derive the mesh from the
/// predictor geometry rather than selecting a template by sample count.
fn locfit_like_evaluation_xs(
    points: &[Point],
    min_x: f64,
    max_x: f64,
    alpha: f64,
) -> Result<Vec<f64>, LocfitError> {
    #[derive(Clone, Copy)]
    struct Cell {
        left: f64,
        left_bandwidth: f64,
        right: f64,
        right_bandwidth: f64,
        depth: usize,
    }
    let neighbors = ((alpha * points.len() as f64).floor() as usize).clamp(1, points.len());
    let bandwidth = |x: f64| {
        let mut distances: Vec<_> = points.iter().map(|point| (point.x - x).abs()).collect();
        select_bandwidth(&mut distances, neighbors)
    };
    let mut xs = vec![min_x, max_x];
    let mut cells = vec![Cell {
        left: min_x,
        left_bandwidth: bandwidth(min_x),
        right: max_x,
        right_bandwidth: bandwidth(max_x),
        depth: 0,
    }];
    while let Some(cell) = cells.pop() {
        if cell.right - cell.left <= 0.8 * cell.left_bandwidth.min(cell.right_bandwidth) {
            continue;
        }
        // Subdivide the current cell, matching R's recursive box geometry.
        // The fallback also handles finite same-sign endpoints whose sum
        // overflows, outside the usual log-mean domain.
        let sum = cell.left + cell.right;
        let midpoint = if sum.is_finite() {
            0.5 * sum
        } else {
            0.5 * cell.left + 0.5 * cell.right
        };
        if midpoint == cell.left || midpoint == cell.right {
            continue;
        }
        if !midpoint.is_finite() || cell.depth >= 48 || xs.len() >= 1024 {
            return Err(LocfitError::InvalidInput(
                "evaluation grid exceeds the finite subdivision limit".into(),
            ));
        }
        let midpoint_bandwidth = bandwidth(midpoint);
        xs.push(midpoint);
        cells.push(Cell {
            left: midpoint,
            left_bandwidth: midpoint_bandwidth,
            depth: cell.depth + 1,
            ..cell
        });
        cells.push(Cell {
            right: midpoint,
            right_bandwidth: midpoint_bandwidth,
            depth: cell.depth + 1,
            ..cell
        });
    }
    xs.sort_by(f64::total_cmp);
    xs.dedup();
    Ok(xs)
}

fn quadratic_boundary_extrapolation(
    x: f64,
    boundary: EvaluationPoint,
    boundary_curvature: f64,
) -> f64 {
    let dx = x - boundary.x;
    (0.5 * boundary_curvature)
        .mul_add(dx, boundary.slope)
        .mul_add(dx, boundary.value)
}

#[derive(Clone, Copy)]
enum QuadraticDesign {
    Local,
    CenteredGlobal,
}

fn quadratic_coefficients(
    z: &[f64],
    y: &[f64],
    weights: &[f64],
    design: QuadraticDesign,
) -> Option<[f64; 3]> {
    let fused_sums = matches!(design, QuadraticDesign::Local);
    if z.len() != y.len() || z.len() != weights.len() {
        return None;
    }

    let mut active_z = Vec::with_capacity(z.len());
    let mut active_y = Vec::with_capacity(y.len());
    let mut active_weights = Vec::with_capacity(weights.len());
    for ((&zi, &yi), &wi) in z.iter().zip(y).zip(weights) {
        if wi > 0.0 && wi.is_finite() && zi.is_finite() && yi.is_finite() {
            active_z.push(zi);
            active_y.push(yi);
            active_weights.push(wi);
        }
    }
    if active_z.is_empty() {
        return None;
    }

    let z = active_z;
    let y = active_y;
    let weights = active_weights;
    let weight_sum = weights.iter().sum::<f64>();
    if weight_sum <= 0.0 {
        return None;
    }

    let mut coefficients = [
        y.iter()
            .zip(&weights)
            .map(|(&yi, &wi)| wi * yi)
            .sum::<f64>()
            / weight_sum,
        0.0,
        0.0,
    ];

    let mut hessian = [[0.0_f64; 3]; 3];
    let mut score = [0.0_f64; 3];
    let mut cubic_moment = 0.0_f64;

    for ((&zi, &yi), &wi) in z.iter().zip(&y).zip(&weights) {
        let basis = [1.0, zi, 0.5 * zi * zi];
        if fused_sums {
            cubic_moment = wi.mul_add(0.5 * zi * zi * zi, cubic_moment);
        }
        let residual = yi
            - coefficients[0] * basis[0]
            - coefficients[1] * basis[1]
            - coefficients[2] * basis[2];
        for row in [0, 1, 2] {
            if fused_sums {
                score[row] = (wi * basis[row]).mul_add(residual, score[row]);
            } else {
                score[row] += wi * basis[row] * residual;
            }
            for col in 0..3 {
                if fused_sums && ((row == 1 && col == 2) || (row == 2 && col == 1)) {
                    continue;
                }
                if fused_sums {
                    hessian[row][col] = (wi * basis[row]).mul_add(basis[col], hessian[row][col]);
                } else {
                    hessian[row][col] += wi * basis[row] * basis[col];
                }
            }
        }
    }

    if fused_sums {
        // These symmetric entries share one weighted cubic moment, avoiding
        // different rounding from multiplying a prior by different columns.
        hessian[1][2] = cubic_moment;
        hessian[2][1] = cubic_moment;
    }
    if matches!(design, QuadraticDesign::CenteredGlobal) {
        // The weighted first moment is zero in centered coordinates. Do not
        // let its floating-point remainder perturb the global curvature.
        hessian[0][1] = 0.0;
        hessian[1][0] = 0.0;
    }
    let delta = scaled_quadratic_solve_3(hessian, score, design)?;
    for index in 0..3 {
        coefficients[index] += delta[index];
    }
    Some(coefficients)
}

fn scaled_quadratic_solve_3(
    matrix: [[f64; 3]; 3],
    rhs: [f64; 3],
    design: QuadraticDesign,
) -> Option<[f64; 3]> {
    let mut scale = [0.0_f64; 3];
    for index in 0..3 {
        if matrix[index][index] > 0.0 {
            scale[index] = 1.0 / matrix[index][index].sqrt();
        }
    }
    if scale.iter().all(|value| *value == 0.0) {
        return None;
    }

    let mut scaled_matrix = [[0.0_f64; 3]; 3];
    let mut scaled_rhs = [0.0_f64; 3];
    for row in 0..3 {
        scaled_rhs[row] = rhs[row] * scale[row];
        for col in 0..3 {
            // Keep the local and centered-fit reduction orders explicit:
            // the R 4.6.2 oracle validates both paths independently.
            scaled_matrix[row][col] = match design {
                QuadraticDesign::Local => matrix[row][col] * (scale[row] * scale[col]),
                QuadraticDesign::CenteredGlobal => matrix[row][col] * scale[row] * scale[col],
            };
        }
    }

    let (eigenvalues, eigenvectors) = symmetric_eigen_decomposition_3(
        scaled_matrix,
        matches!(design, QuadraticDesign::CenteredGlobal),
    );
    let max_eigenvalue = eigenvalues.iter().copied().fold(0.0_f64, f64::max);
    if max_eigenvalue <= 0.0 {
        return Some([0.0; 3]);
    }

    let tolerance = 1e-8 * max_eigenvalue;
    let mut projected_rhs = [0.0_f64; 3];
    for eigen_index in 0..3 {
        // Fuse each product with its accumulation to avoid an extra rounding
        // before projecting the score onto the eigenbasis.
        projected_rhs[eigen_index] = (0..3).fold(0.0, |projection, row| {
            eigenvectors[row][eigen_index].mul_add(scaled_rhs[row], projection)
        });
    }

    // Preserve below-tolerance projections for the rank-deficient cells
    // covered by the R 4.6.2 synthetic matrix.
    for eigen_index in 0..3 {
        let eigenvalue = eigenvalues[eigen_index];
        if eigenvalue > tolerance {
            projected_rhs[eigen_index] /= eigenvalue;
        }
    }

    let mut scaled_solution = [0.0_f64; 3];
    for eigen_index in 0..3 {
        for row in [0, 1, 2] {
            scaled_solution[row] += eigenvectors[row][eigen_index] * projected_rhs[eigen_index];
        }
    }

    let mut solution = [0.0_f64; 3];
    for index in 0..3 {
        solution[index] = scaled_solution[index] * scale[index];
    }
    Some(solution)
}

fn symmetric_eigen_decomposition_3(
    mut matrix: [[f64; 3]; 3],
    fused_radius: bool,
) -> ([f64; 3], [[f64; 3]; 3]) {
    // Fixed row/column Jacobi sweeps keep repeated-point cells aligned with
    // locfit's scaled normal-equation solve, where tiny rotation-order
    // differences are visible in parity fixtures.
    let mut vectors = [[0.0_f64; 3]; 3];
    for (index, row) in vectors.iter_mut().enumerate() {
        row[index] = 1.0;
    }

    for _ in 0..20 {
        let mut moved = false;
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            if matrix[p][q] * matrix[p][q] <= 1e-15 * (matrix[p][p] * matrix[q][q]).abs() {
                continue;
            }

            let mut cosine = (matrix[q][q] - matrix[p][p]) / 2.0;
            let mut sine = -matrix[p][q];
            let radius = if fused_radius {
                cosine.mul_add(cosine, sine * sine).sqrt()
            } else {
                (cosine * cosine + sine * sine).sqrt()
            };
            cosine /= radius;
            sine = ((1.0 - cosine) / 2.0).sqrt() * if sine > 0.0 { 1.0 } else { -1.0 };
            cosine = ((1.0 + cosine) / 2.0).sqrt();

            for index in [0, 1, 2] {
                let left = matrix[p][index];
                let right = matrix[q][index];
                matrix[p][index] = left * cosine + right * sine;
                matrix[q][index] = right * cosine - left * sine;
            }
            for row in &mut matrix {
                let left = row[p];
                let right = row[q];
                row[p] = left * cosine + right * sine;
                row[q] = right * cosine - left * sine;
            }
            matrix[p][q] = 0.0;
            matrix[q][p] = 0.0;

            for row in &mut vectors {
                let left = row[p];
                let right = row[q];
                row[p] = left * cosine + right * sine;
                row[q] = right * cosine - left * sine;
            }
            moved = true;
        }

        if !moved {
            break;
        }
    }

    ([matrix[0][0], matrix[1][1], matrix[2][2]], vectors)
}

fn cubic_hermite(x: f64, left: EvaluationPoint, right: EvaluationPoint) -> f64 {
    let x0 = left.x;
    let x1 = right.x;
    let y0 = left.value;
    let y1 = right.value;
    let m0 = left.slope;
    let m1 = right.slope;
    let h = x1 - x0;
    if h == 0.0 {
        return y0;
    }

    let t = (x - x0) / h;
    let a = 2.0 * (y0 - y1) + h * (m0 + m1);
    let b = 3.0 * (y1 - y0) - h * (2.0 * m0 + m1);
    let c = h * m0;
    a.mul_add(t, b).mul_add(t, c).mul_add(t, y0)
}

#[cfg(test)]
mod tests {
    use super::{Point, locfit_like_evaluation_xs};

    fn points(n: usize, varied_weights: bool, repeated_x: bool) -> Vec<Point> {
        (0..n)
            .map(|index| Point {
                x: if repeated_x && index == 1 {
                    0.0
                } else {
                    index as f64
                },
                y: 0.0,
                weight: if varied_weights {
                    (index + 1) as f64
                } else {
                    1.0
                },
            })
            .collect()
    }

    fn fractions(n: usize, varied_weights: bool, repeated_x: bool) -> Vec<f64> {
        let points = points(n, varied_weights, repeated_x);
        let min_x = points
            .iter()
            .map(|point| point.x)
            .fold(f64::INFINITY, f64::min);
        let max_x = points
            .iter()
            .map(|point| point.x)
            .fold(f64::NEG_INFINITY, f64::max);
        locfit_like_evaluation_xs(&points, min_x, max_x, 0.7)
            .unwrap()
            .into_iter()
            .map(|x| (x - min_x) / (max_x - min_x))
            .collect()
    }

    #[test]
    fn locfit_like_grid_uses_quarters_for_typical_small_fit() {
        assert_eq!(fractions(30, true, false), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    }

    #[test]
    fn locfit_like_grid_uses_eighths_for_tiny_weighted_fit() {
        assert_eq!(
            fractions(7, true, false),
            vec![0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]
        );
    }

    #[test]
    fn locfit_like_grid_matches_r_box_on_four_uniform_weighted_points() {
        assert_eq!(
            fractions(4, true, false),
            vec![0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]
        );
    }

    #[test]
    fn locfit_like_grid_matches_r_box_on_five_uniform_weighted_points() {
        assert_eq!(
            fractions(5, true, false),
            vec![0.0, 0.125, 0.25, 0.375, 0.5, 0.625, 0.75, 0.875, 1.0]
        );
    }

    #[test]
    fn locfit_like_grid_matches_r_box_on_uniform_predictors_with_a_tie() {
        assert_eq!(fractions(12, true, true), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    }

    #[test]
    fn locfit_like_grid_matches_r_box_on_large_uniform_predictors() {
        assert_eq!(fractions(384, true, false), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    }

    #[test]
    fn locfit_like_grid_matches_r_box_on_large_uniform_predictors_with_a_tie() {
        assert_eq!(fractions(384, true, true), vec![0.0, 0.25, 0.5, 0.75, 1.0]);
    }
}
