use super::assert_close;
use rcompat_locfit::{LocalFit, LocalRegressionConfig, LocfitError, PredictionMethod};

#[test]
fn generic_constant_fit_predicts_constant() {
    let x = [-2.0, -1.0, 0.0, 1.0, 2.0];
    let y = [7.25; 5];
    let fit = LocalFit::fit(&x, &y, None, LocalRegressionConfig::default()).unwrap();
    assert_close(fit.predict_one(0.3).unwrap(), 7.25, 1e-10);
}

#[test]
fn tied_predictors_keep_input_order_during_weighted_reduction() {
    // The two large terms cancel exactly only if summed before the unit term.
    let large = 2.0_f64.powi(55);
    let x = [1.0, 1.0, 0.0, -2.0, 2.0];
    let y = [large, -large, 1.0, 9.0, 9.0];
    let config = LocalRegressionConfig {
        alpha: 0.8,
        degree: 0,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, None, config).unwrap();
    // At bandwidth 2, the weights at x = 1 are each (7/8)^3.
    assert_eq!(fit.predict_one(0.0).unwrap(), 256.0 / 599.0);
}

#[test]
fn degree_downgrade_reselects_the_bandwidth() {
    let config = LocalRegressionConfig {
        alpha: 0.1,
        min_points: 1,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&[2.0, 0.0, 1.0], &[9.0, 3.0, 7.0], None, config).unwrap();
    assert_eq!(fit.predict_one_with_derivative(0.0).unwrap(), (3.0, 0.0));
}

#[test]
fn zero_bandwidth_mean_survives_extreme_weights() {
    let x = [0., 0., 0., 0., 0., 1.];
    let y = [0.1, 0.2, 0.3, 0.4, 0.5, 7.0];
    // The last point has a different predictor and must not affect the mean.
    for scale in [f64::from_bits(1), 1.0, f64::MAX / 4.0] {
        let weights = [scale, scale, scale, scale, 2.0 * scale, 1.0];
        let fit = LocalFit::fit(&x, &y, Some(&weights), LocalRegressionConfig::default()).unwrap();
        let (value, slope) = fit.predict_one_with_derivative(0.0).unwrap();
        assert_close(value, 1.0 / 3.0, 1e-15);
        assert_eq!(slope, 0.0);
    }
}

#[test]
fn zero_bandwidth_mean_can_have_a_finite_result_even_if_the_sum_overflows() {
    let x = [0.0; 3];
    let y = [f64::MAX; 3];
    let fit = LocalFit::fit(&x, &y, None, LocalRegressionConfig::default()).unwrap();
    assert_eq!(fit.predict_one(0.0), Ok(f64::MAX));
}

#[test]
fn tiny_weights_can_still_carry_a_large_response() {
    let x = [0.0; 3];
    let y = [1e-200, 1e300, 1e-300];
    let weights = [1e200, 1e-300, 1e-300];
    let fit = LocalFit::fit(&x, &y, Some(&weights), LocalRegressionConfig::default()).unwrap();
    // The first two weighted responses both equal one.
    assert_close(fit.predict_one(0.0).unwrap() * 1e200, 2.0, 1e-14);
}

#[test]
fn generic_linear_fit_predicts_line() {
    let x = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0];
    let y: Vec<_> = x.iter().map(|&x| 2.0 * x + 1.5).collect();
    let config = LocalRegressionConfig {
        alpha: 1.0,
        degree: 1,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, None, config).unwrap();
    assert_close(fit.predict_one(0.75).unwrap(), 3.0, 1e-10);
}

#[test]
fn generic_linear_fit_reports_local_slope() {
    let x = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0];
    let y: Vec<_> = x.iter().map(|&x| 2.0 * x + 1.5).collect();
    let config = LocalRegressionConfig {
        alpha: 1.0,
        degree: 1,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, None, config).unwrap();
    let (value, slope) = fit.predict_one_with_derivative(0.75).unwrap();
    assert_close(value, 3.0, 1e-10);
    assert_close(slope, 2.0, 1e-10);
}

#[test]
fn hermite_prediction_preserves_exact_line() {
    let x: Vec<_> = (0..120).map(|index| index as f64 / 10.0).collect();
    let y: Vec<_> = x.iter().map(|&x| -0.5 * x + 2.0).collect();
    let config = LocalRegressionConfig {
        alpha: 0.7,
        degree: 1,
        prediction_method: PredictionMethod::LocfitHermiteApprox,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, None, config).unwrap();
    assert_close(fit.predict_one(-2.0).unwrap(), 3.0, 1e-10);
    assert_close(fit.predict_one(3.25).unwrap(), 0.375, 1e-10);
    assert_close(fit.predict_one(13.0).unwrap(), -4.5, 1e-10);
}

#[test]
fn generic_quadratic_fit_predicts_quadratic_near_training_range() {
    let x = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0];
    let y: Vec<_> = x.iter().map(|&x| 0.5 * x * x - 2.0 * x + 4.0).collect();
    let config = LocalRegressionConfig {
        alpha: 1.0,
        degree: 2,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, None, config).unwrap();
    assert_close(fit.predict_one(0.5).unwrap(), 3.125, 1e-10);
}

#[test]
fn changing_predictor_units_keeps_the_quadratic_and_rescales_the_slope() {
    let t = [-3.0, -2.0, -1.0, 0.0, 1.0, 2.0, 3.0];
    let y = t.map(|v| v * v);
    for unit in [1.0, 1e-4, 1e-7, 1e4] {
        let x = t.map(|v| v * unit);
        let config = LocalRegressionConfig {
            alpha: 1.0,
            ..LocalRegressionConfig::default()
        };
        let fit = LocalFit::fit(&x, &y, None, config).unwrap();
        let (value, slope) = fit.predict_one_with_derivative(0.5 * unit).unwrap();
        assert_close(value, 0.25, 1e-12);
        assert_close(slope * unit, 1.0, 1e-12);
    }
}

#[test]
fn a_common_weight_factor_does_not_make_a_line_singular() {
    let x = [-2.0, -1.0, 0.0, 1.0, 2.0];
    let y = x.map(|v| 2.0 * v + 1.0);
    let weights = [1e-15, 2e-15, 3e-15, 4e-15, 5e-15];
    let config = LocalRegressionConfig {
        alpha: 1.0,
        degree: 1,
        allow_degree_downgrade: false,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &y, Some(&weights), config).unwrap();
    let (value, slope) = fit.predict_one_with_derivative(0.25).unwrap();
    assert_close(value, 1.5, 1e-12);
    assert_close(slope, 2.0, 1e-12);
}

#[test]
fn points_exactly_at_the_bandwidth_have_zero_weight() {
    // 49 * (1 / 49) rounds just below 1, but the tricube weight is still zero.
    let x = [-49.0, 49.0, 49.0];
    let config = LocalRegressionConfig {
        degree: 0,
        ..LocalRegressionConfig::default()
    };
    let fit = LocalFit::fit(&x, &[1.0; 3], None, config).unwrap();
    assert_eq!(fit.predict_one(0.0), Err(LocfitError::SingularFit));
}

#[test]
fn large_weights_do_not_hide_a_rank_deficient_quadratic() {
    // x = 4 is on the boundary, leaving only two distinct predictors.
    let x = [1.0, 1.0, 1.0, 2.0, 2.0, 2.0, 4.0];
    let weights = [1e12, 2e12, 3e12, 4e12, 5e12, 6e12, 7e12];
    for allow_degree_downgrade in [false, true] {
        let config = LocalRegressionConfig {
            alpha: 1.0,
            allow_degree_downgrade,
            ..LocalRegressionConfig::default()
        };
        let fit = LocalFit::fit(&x, &x, Some(&weights), config).unwrap();
        let result = fit.predict_one(1.375);
        if allow_degree_downgrade {
            assert_close(result.unwrap(), 1.375, 1e-12);
        } else {
            assert_eq!(result, Err(LocfitError::SingularFit));
        }
    }
}
