use crate::eval;
use num_complex::Complex64 as C;

/// Частотные характеристики объекта в одной точке.
#[derive(Clone, Copy, Debug)]
pub struct FrequencyPoint {
    pub omega: f64,
    pub real: f64,
    pub imag: f64,
    pub amplitude: f64,
    pub phase_deg: f64,
    pub db: f64,
}

/// Логарифмическая сетка независима от шага оптимизации.
/// None обозначает особую точку, в которой график необходимо разорвать.
pub fn response(b: &[f64], a: &[f64], start: f64, end: f64, count: usize)
    -> Result<Vec<Option<FrequencyPoint>>, String>
{
    if b.is_empty() || a.is_empty() || !start.is_finite() || !end.is_finite()
        || start <= 0.0 || end < start || !(2..=100_000).contains(&count)
    { return Err("Некорректный диапазон частотных характеристик".into()); }
    let mut previous: Option<f64> = None;
    let mut result = Vec::with_capacity(count);
    for i in 0..count {
        let omega = (start.ln() + (end.ln()-start.ln()) * i as f64 / (count-1) as f64).exp();
        let jw = C::new(0.0, omega);
        let w = eval(b,jw) / eval(a,jw);
        let amplitude = w.norm();
        if !w.re.is_finite() || !w.im.is_finite() || !amplitude.is_finite() {
            result.push(None);
            previous = None;
            continue;
        }
        let mut phase = if amplitude == 0.0 { f64::NAN } else { w.arg().to_degrees() };
        // atan2 (arg) учитывает четверть; развёртка устраняет скачки на 360°.
        if let Some(p) = previous {
            if phase.is_finite() { phase += 360.0 * ((p-phase)/360.0).round(); }
        }
        previous = phase.is_finite().then_some(phase);
        result.push(Some(FrequencyPoint { omega, real:w.re, imag:w.im,
            amplitude, phase_deg:phase, db:20.0*amplitude.log10() }));
    }
    Ok(result)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn first_order_reference() {
        let p = response(&[1.0], &[1.0,1.0], 1.0, 1.0, 2).unwrap()[0].unwrap();
        assert!((p.real-0.5).abs()<1e-12);
        assert!((p.imag+0.5).abs()<1e-12);
        assert!((p.amplitude-0.5_f64.sqrt()).abs()<1e-12);
        assert!((p.phase_deg+45.0).abs()<1e-12);
        assert!((p.db+3.01029995664).abs()<1e-10);
    }
    #[test]
    fn phase_unwrap() {
        let p=response(&[1.0], &[1.0,3.0,3.0,1.0], 0.01,100.0,1000).unwrap();
        assert!(p.last().unwrap().unwrap().phase_deg < -260.0);
    }
    #[test]
    fn invalid_range() {
        assert!(response(&[1.0], &[1.0,1.0],0.0,1.0,10).is_err());
    }
}
