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
        start: 2.0, end: 2.0, step: 0.1, allow_negative: false,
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
    assert!(m.warnings(settings()).iter().any(|msg| msg.contains("Фазовый запас") && msg.contains("ниже")));
}

#[test]
fn undefined_dc_gain_or_zero_dc_gain_prevents_synthesis() {
    assert!(scan(&[1.0], &[1.0, 0.0], settings()).is_err());
    assert!(scan(&[1.0, 0.0], &[1.0, 3.0, 2.0], settings()).is_err());
}

#[test]
fn decimal_grid_includes_aligned_endpoint() {
    let s = Settings { start: 0.1, end: 0.3, step: 0.1, ..settings() };
    let result = scan(&[1.0], &[1.0, 1.0], s).unwrap();
    assert_eq!(result.points.len(), 3);
    close(result.points[2].omega, 0.3, 1e-14);
}

#[test]
fn oscillation_matches_supplied_example_and_uses_global_eta() {
    use num_complex::Complex64 as C;
    use pid_synthesis::project::spectrum;
    let pair = [C::new(-0.643, 0.58), C::new(-0.643, -0.58)];
    let s = spectrum(&pair).unwrap();
    close(s.mu, 0.58 / 0.643, 1e-12);
    close(s.mu, 0.902, 0.0005);
    let s = spectrum(&[pair[0], pair[1], C::new(-0.2, 0.0),
        C::new(-3.0, 8.0), C::new(-3.0, -8.0)]).unwrap();
    close(s.mu, 2.9, 1e-12);
    close(s.stiffness, 15.0, 1e-12);
    assert_eq!(spectrum(&[C::new(-1.0, 0.0)]).unwrap().mu, 0.0);
}

#[test]
fn unstable_second_order_uses_global_eta_in_scan() {
    let result = scan(&[1.0], &[1.0,-3.0,2.0], settings()).unwrap();
    let best = result.candidates.iter()
        .min_by(|a,b| a.overshoot.total_cmp(&b.overshoot)).unwrap();
    close(best.omega, 7.12, 1e-9);
    close(best.overshoot, 85.28718524, 1e-5);
}

#[test]
fn signed_mode_roundtrips_and_old_projects_keep_their_policy() {
    use pid_synthesis::project::{encode, decode};
    let mut s = Settings { start: 1.25, end: 1.25, ..settings() };
    let old = encode("1", "1 1", s).unwrap();
    assert!(old.starts_with("PID-SYNTHESIS-1\n"));
    assert!(!decode(&old).unwrap().2.allow_negative);
    assert!(scan(&[-1.0], &[1.0,1.0], s).is_err());
    s.allow_negative = true;
    let saved = encode("-1", "1 1", s).unwrap();
    let restored = decode(&saved).unwrap().2;
    assert!(restored.allow_negative);
    let result = scan(&[-1.0], &[1.0,1.0], restored).unwrap();
    close(result.candidates[0].pid.ki, -1.0, 1e-12);
}

#[test]
fn grid_does_not_round_up_partial_step_or_bypass_limit() {
    let s = Settings { start: 0.1, end: 0.29, step: 0.1, ..settings() };
    let result = scan(&[1.0], &[1.0,1.0], s).unwrap();
    assert_eq!(result.points.len(), 2);
    close(result.points[1].omega, 0.2, 1e-14);
    let large = Settings { end: 20000.1, ..s };
    assert!(pid_synthesis::project::validate("1","1 1",large).is_err());
    assert!(scan(&[1.0], &[1.0,1.0], large).is_err());
}

#[test]
fn margin_warnings_check_every_crossing_and_missing_data() {
    use pid_synthesis::stability::{Crossing, Margins};
    let mut m = Margins::default();
    assert_eq!(m.warnings(settings()).len(), 2);
    m.gain.push(Crossing { omega: 1.0, margin: 2.0 });
    m.phase.push(Crossing { omega: 2.0, margin: 45.0 });
    assert!(m.warnings(settings()).is_empty());
    m.gain.push(Crossing { omega: 3.0, margin: 1.1 });
    assert_eq!(m.warnings(settings()).len(), 1);
    m.singular = true;
    assert_eq!(m.warnings(settings()).len(), 2);
}
