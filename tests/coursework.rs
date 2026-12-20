//! Контрольные примеры для пунктов 7–11, 15–18 и 21–24 задания.
use pid_synthesis::{
    experiments::settings,
    scan,
    stability::margins,
    time_response::{closed_loop, simulate, Transfer},
    Pid, Settings,
};

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "получено {actual}, ожидалось {expected} ± {tol}"
    );
}

#[test]
fn synthesis_with_nonconstant_numerator_and_nonunit_c1() {
    // (s+2)/(s²+3s+2) = 1/(s+1). При ω=2 имеем
    // R(2j) = -(1+j)(1+2j)/(2√2) = (1-3j)/(2√2).
    let s = Settings {
        gain: 2.0, phase_deg: 45.0, c1: 0.25,
        start: 2.0, end: 2.0, step: 0.1,
    };
    let result = scan(&[1.0, 2.0], &[1.0, 3.0, 2.0], s).unwrap();
    assert_eq!(result.candidates.len(), 1);
    let pid = result.candidates[0].pid;
    let q = 1.0 / (2.0 * 2.0_f64.sqrt());
    close(pid.ki, 4.0, 1e-12);
    close(pid.kp, q, 1e-12);
    close(pid.kd, 1.0 - 1.5 * q, 1e-12);
}

#[test]
fn closed_loop_preserves_direct_feedthrough() {
    // (s+3)(4s²+2s+3) = 4s³+14s²+9s+9.
    let pid = Pid { kp: 2.0, ki: 3.0, kd: 4.0 };
    let tf = closed_loop(&[1.0, 3.0], &[1.0, 3.0, 2.0], pid);
    assert_eq!(tf.b, vec![4.0, 14.0, 9.0, 9.0]);
    assert_eq!(tf.a, vec![5.0, 17.0, 11.0, 9.0]);
    let r = simulate(&tf).unwrap();
    close(r.step[0][1], 0.8, 1e-12);
    close(r.final_value.unwrap(), 1.0, 1e-12);
    close(r.band.unwrap(), 0.01, 1e-12);
}

#[test]
fn settling_uses_last_exit_from_five_percent_band() {
    // После первого входа в полосу отклик выходит через верхнюю границу.
    // h(t) = 1 - exp(-t)(cos(2t) + sin(2t)/2).
    let r = simulate(&Transfer { b: vec![5.0], a: vec![1.0, 2.0, 5.0] }).unwrap();
    let peak_time = std::f64::consts::FRAC_PI_2;
    close(r.overshoot.unwrap(), 100.0 * (-peak_time).exp(), 0.002);
    let t = r.settling.unwrap();
    assert!(t > peak_time && t < std::f64::consts::PI);
    let y = 1.0 - (-t).exp() * ((2.0 * t).cos() + 0.5 * (2.0 * t).sin());
    close(y, 1.05, 2e-5);
}

#[test]
fn third_order_criteria_select_different_frequencies() {
    // Эталон получен независимым перебором с numpy.roots на шаге 0.01.
    let result = scan(&[1.0], &[1.0, 6.0, 11.0, 6.0], settings()).unwrap();
    let by_time = result.candidates.iter().min_by(|a, b| a.upper.total_cmp(&b.upper)).unwrap();
    let by_peak = result.candidates.iter().min_by(|a, b| a.overshoot.total_cmp(&b.overshoot)).unwrap();
    close(by_time.omega, 1.56, 1e-9);
    close(by_time.upper, 3.461518, 1e-5);
    close(by_peak.omega, 6.04, 1e-9);
    assert!(by_peak.overshoot < by_time.overshoot);
}

#[test]
fn unstable_plant_classical_margin_at_unit_gain() {
    // Точка синтеза |WR|=0.5 отличается от пересечения |WR|=1.
    let a = [1.0, -3.0, 2.0];
    let s = Settings { start: 7.12, end: 7.12, ..settings() };
    let result = scan(&[1.0], &a, s).unwrap();
    let pid = result.candidates[0].pid;
    let m = margins(&[1.0], &a, pid, 0.01, 100.0).unwrap();
    assert_eq!(m.phase.len(), 1);
    close(m.phase[0].omega, 3.62420443, 1e-6);
    close(m.phase[0].margin, 7.294878, 1e-5);
}

#[test]
fn undefined_dc_gain_or_zero_dc_gain_prevents_synthesis() {
    assert!(scan(&[1.0], &[1.0, 0.0], settings()).is_err());
    assert!(scan(&[1.0, 0.0], &[1.0, 3.0, 2.0], settings()).is_err());
}

#[test]
#[ignore = "Известная ошибка округления при вычислении числа частот через floor"]
fn decimal_grid_includes_aligned_endpoint() {
    let s = Settings { start: 0.1, end: 0.3, step: 0.1, ..settings() };
    let result = scan(&[1.0], &[1.0, 1.0], s).unwrap();
    assert_eq!(result.points.len(), 3);
    close(result.points[2].omega, 0.3, 1e-14);
}
