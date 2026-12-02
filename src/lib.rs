use nalgebra::DMatrix;
use num_complex::Complex64 as C;

/// Коэффициенты полиномов располагаются от старшей степени к младшей.
pub fn eval(p: &[f64], s: C) -> C {
    p.iter().fold(C::new(0.0, 0.0), |v, &a| v*s+a)
}

pub fn parse(s: &str) -> Result<Vec<f64>, String> {
    let p: Vec<f64> = s.split(|c: char| c == ';' || c.is_whitespace())
        .filter(|x| !x.is_empty()).map(|x| x.replace(',', ".").parse::<f64>())
        .collect::<Result<_,_>>().map_err(|_| "Некорректные коэффициенты".to_string())?;
    if p.is_empty() || p.iter().any(|x| !x.is_finite()) || p[0] == 0.0 {
        return Err("Введите конечные коэффициенты с ненулевым старшим коэффициентом".into());
    }
    Ok(p)
}

pub fn roots(p: &[f64]) -> Vec<C> {
    let n = p.len()-1;
    if n == 0 { return vec![]; }
    // Собственные числа сопровождающей матрицы.
    let mut m = DMatrix::<f64>::zeros(n,n);
    for j in 0..n { m[(0,j)] = -p[j+1]/p[0]; }
    for i in 1..n { m[(i,i-1)] = 1.0; }
    m.complex_eigenvalues().iter().copied().collect()
}

#[derive(Clone, Copy, Debug)]
pub struct Pid { pub kp: f64, pub ki: f64, pub kd: f64 }
#[derive(Clone, Debug)]
pub struct Candidate { pub omega: f64, pub pid: Pid, pub lower: f64, pub upper: f64, pub overshoot: f64 }
#[derive(Clone, Copy)]
pub struct Settings { pub gain: f64, pub phase_deg: f64, pub c1: f64, pub start: f64, pub end: f64, pub step: f64 }

pub fn characteristic(b: &[f64], a: &[f64], pid: Pid) -> Vec<f64> {
    let mut sa = a.to_vec(); sa.push(0.0);
    let mut br = vec![0.0; b.len()+2];
    for (i,&v) in b.iter().enumerate() {
        for (j,k) in [pid.kd,pid.kp,pid.ki].into_iter().enumerate() { br[i+j] += v*k; }
    }
    let n = sa.len().max(br.len());
    let mut c = vec![0.0;n];
    for (i,v) in sa.iter().enumerate() { c[n-sa.len()+i] += v; }
    for (i,v) in br.iter().enumerate() { c[n-br.len()+i] += v; }
    let first = c.iter().position(|x| *x != 0.0).unwrap_or(n-1);
    c[first..].to_vec()
}

#[derive(Clone,Debug)]
pub struct ScanPoint {pub omega:f64,pub pid:Option<Pid>,pub status:&'static str}
#[derive(Debug)]
pub struct Scan {pub points:Vec<ScanPoint>,pub candidates:Vec<Candidate>}
pub fn sweep(b:&[f64],a:&[f64],s:Settings)->Result<Vec<Candidate>,String>{
    scan(b,a,s).map(|r|r.candidates)
}
pub fn scan(b: &[f64], a: &[f64], s: Settings) -> Result<Scan, String> {
    if b.is_empty() || a.len()<2 || a.len()>32 || b.len()>=a.len() || b[0]==0.0 || a[0]==0.0 || b.iter().chain(a).any(|v| !v.is_finite()) {
        return Err("Требуется строго правильная передаточная функция порядка 1–31".into());
    }
    if [s.gain,s.phase_deg,s.c1,s.start,s.end,s.step].iter().any(|v| !v.is_finite()) || s.gain<=0.0 || s.c1<=0.0 || s.start<=0.0 || s.end<s.start || s.step<=0.0 { return Err("Некорректные параметры поиска".into()); }
    let count = ((s.end-s.start)/s.step).floor()+1.0;
    if count>200_000.0 { return Err("Слишком много частот: максимум 200000".into()); }
    let k = b[b.len()-1]/a[a.len()-1];
    let ki = 1.0/(k*s.c1);
    if !k.is_finite() || k==0.0 || !ki.is_finite() || ki<0.0 { return Err("Формула пункта 10 требует допустимого ненулевого W(0) и Ki >= 0".into()); }
    let mut out = Vec::new();
    let mut points=Vec::with_capacity(count as usize);
    for i in 0..count as usize {
        let omega = s.start+i as f64*s.step;
        let jw = C::new(0.0,omega);
        let w = eval(b,jw)/eval(a,jw);
        let r = C::from_polar(1.0/s.gain,(-180.0+s.phase_deg).to_radians())/w;
        let pid = Pid { kp:r.re, ki, kd:(r.im+ki/omega)/omega };
        if [pid.kp,pid.kd].iter().any(|v| !v.is_finite()) {
            points.push(ScanPoint{omega,pid:None,status:"undefined"});continue;
        }
        if pid.kp<0.0 || pid.kd<0.0 {
            points.push(ScanPoint{omega,pid:Some(pid),status:"negative_pid"});continue;
        }
        let p = characteristic(b,a,pid);
        if p.len()<2 || p.iter().any(|v| !v.is_finite()) {
            points.push(ScanPoint{omega,pid:Some(pid),status:"undefined"});continue;
        }
        let poles = roots(&p);
        if poles.iter().any(|z| !z.re.is_finite() || !z.im.is_finite()) {
            points.push(ScanPoint{omega,pid:Some(pid),status:"undefined"});continue;
        }
        if poles.iter().any(|z|z.re>=-1e-9){
            points.push(ScanPoint{omega,pid:Some(pid),status:"unstable_or_boundary"});continue;
        }
        let eta = poles.iter().map(|z| -z.re).fold(f64::INFINITY,f64::min);
        let gamma = poles.iter().map(|z| -z.re).fold(0.0,f64::max);
        let mu = poles.iter().filter(|z| z.im.abs()>1e-8).max_by(|a,b| a.re.total_cmp(&b.re)).map_or(0.0,|z| z.im.abs()/(-z.re));
        let overshoot = if mu==0.0 {0.0} else {100.0*(-std::f64::consts::PI/mu).exp()};
        points.push(ScanPoint{omega,pid:Some(pid),status:"accepted"});
        out.push(Candidate {omega,pid,lower:3.0/gamma,upper:3.0/eta,overshoot});
    }
    Ok(Scan{points,candidates:out})
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test] fn polynomial() { assert_eq!(eval(&[1.0,3.0,2.0],C::new(1.0,0.0)).re,6.0); }
    #[test] fn characteristic_test() { assert_eq!(characteristic(&[1.0], &[1.0,3.0,2.0], Pid{kp:2.0,ki:1.0,kd:4.0}),vec![1.0,7.0,4.0,1.0]); }
    #[test] fn poles() { let mut p:Vec<_>=roots(&[1.0,3.0,2.0]).iter().map(|z|z.re).collect(); p.sort_by(f64::total_cmp); assert!((p[0]+2.0).abs()<1e-8 && (p[1]+1.0).abs()<1e-8); }
    #[test] fn parsing() { assert_eq!(parse("1; 2,5").unwrap(),vec![1.0,2.5]); assert!(parse("0; 1").is_err()); }
}

pub mod frequency;

pub mod time_response;

pub mod stability;
pub mod resources;

pub mod experiments;

pub mod project;
