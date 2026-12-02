use crate::{characteristic, roots, Pid};
use nalgebra::{DMatrix, DVector};

#[derive(Clone, Debug)]
pub struct Transfer { pub b: Vec<f64>, pub a: Vec<f64> }
#[derive(Clone, Debug)]
pub struct TimeResponse {
    pub step: Vec<[f64;2]>, pub impulse: Vec<[f64;2]>,
    pub stable: bool, pub final_value: Option<f64>, pub band: Option<f64>,
    pub settling: Option<f64>, pub overshoot: Option<f64>, pub peak: [f64;2],
    pub horizon: f64, pub direct: f64,
}
pub fn closed_loop(b:&[f64],a:&[f64],pid:Pid)->Transfer {
    let mut n=vec![0.0;b.len()+2];
    for (i,v) in b.iter().enumerate() {
        for (j,k) in [pid.kd,pid.kp,pid.ki].iter().enumerate(){n[i+j]+=v*k;}
    }
    let first=n.iter().position(|v|*v!=0.0).unwrap_or(n.len()-1);
    Transfer{b:n[first..].to_vec(),a:characteristic(b,a,pid)}
}
pub fn polynomial(p:&[f64])->String {
    let mut out=String::new();
    for (i,&v) in p.iter().enumerate(){
        if v==0.0 {continue;}
        let power=p.len()-1-i;
        if out.is_empty(){if v<0.0{out.push('-');}}
        else {out.push_str(if v<0.0{" - "}else{" + "});}
        if power==0 || v.abs()!=1.0 {out.push_str(&crate::project::decimal(v.abs()));}
        if power>0 {out.push('s');if power>1{out.push_str(&format!("^{power}"));}}
    }
    if out.is_empty(){"0".into()}else{out}
}
/// Численное обратное преобразование Лапласа через каноническую
/// реализацию в пространстве состояний. Матричная экспонента допускает кратные полюса.
pub fn simulate(tf:&Transfer)->Result<TimeResponse,String>{
    let a=&tf.a;let b=&tf.b;
    if a.len()<2 || b.is_empty() || b.len()>a.len() || a[0]==0.0 ||
        a.iter().chain(b).any(|v|!v.is_finite()) {return Err("Некорректная передаточная функция".into());}
    let n=a.len()-1;
    if n>32{return Err("Временной расчёт ограничен порядком 32".into());}
    let poles=roots(a);
    if poles.iter().any(|z|!z.re.is_finite()||!z.im.is_finite()){return Err("Не удалось найти полюса".into());}
    let stable=poles.iter().all(|z|z.re < -1e-9);
    let alpha=poles.iter().map(|z|z.re).fold(f64::NEG_INFINITY,f64::max);
    let horizon=if stable{(16.0/(-alpha)).min(1e6)}else if alpha>1e-9{(8.0/alpha).min(100.0)}else{20.0};
    // Кусочно-равномерная сетка: быстрые затухающие моды требуют малого
    // шага только в начале. После 40 постоянных времени их экспонента
    // подавлена до exp(-40); это эвристика, а не строгая оценка остатка.
    let cutoff=|z:&num_complex::Complex64|if z.re < -1e-9 {(40.0/(-z.re)).min(horizon)}else{horizon};
    let mut ends:Vec<f64>=poles.iter().map(cutoff).collect();
    ends.push(horizon);
    ends.sort_by(f64::total_cmp);
    ends.dedup();
    let mut segments=Vec::new();
    let mut start=0.0;
    let mut count=0usize;
    for end in ends{
        if end<=start{continue;}
        let rate=poles.iter().filter(|z|cutoff(z)>start).map(|z|z.norm()).fold(0.0,f64::max);
        let required=((end-start)*(30.0*rate).max(2000.0/horizon)).ceil().max(1.0);
        if !required.is_finite()||required>200_000.0 || count+required as usize>200_000{
            return Err("Даже неравномерная сетка требует более 200000 интервалов: длительные быстрые колебания".into());
        }
        let intervals=required as usize;
        segments.push((start,end,intervals));
        count+=intervals;
        start=end;
    }
    let mut padded=vec![0.0;n+1];
    for (i,v) in b.iter().enumerate(){padded[n+1-b.len()+i]=v/a[0];}
    let direct=padded[0];
    let c=DVector::from_iterator(n,(0..n).map(|i|padded[n-i]-direct*a[n-i]/a[0]));
    let mut m=DMatrix::<f64>::zeros(n+1,n+1);
    for i in 0..n-1{m[(i,i+1)]=1.0;}
    for j in 0..n{m[(n-1,j)]=-a[n-j]/a[0];}
    m[(n-1,n)]=1.0;
    let mut x=DVector::<f64>::zeros(n+1);x[n]=1.0;
    let mut impulse=DVector::<f64>::zeros(n+1);impulse[n-1]=1.0;
    let mut steps=Vec::with_capacity(count+1);let mut impulses=Vec::with_capacity(count+1);
    steps.push([0.0,direct]);impulses.push([0.0,c[n-1]]);
    for (start,end,intervals) in segments{
        let dt=(end-start)/intervals as f64;
        let e=(&m*dt).exp();
        if e.iter().any(|v|!v.is_finite()){return Err("Переполнение матричной экспоненты".into());}
        for i in 1..=intervals{
            x=&e*x;impulse=&e*impulse;
            let t=if i==intervals{end}else{start+i as f64*dt};
            let y=direct+(0..n).map(|j|c[j]*x[j]).sum::<f64>();
            let w=(0..n).map(|j|c[j]*impulse[j]).sum::<f64>();
            if !y.is_finite()||!w.is_finite(){return Err("Переполнение при расчёте отклика".into());}
            steps.push([t,y]);impulses.push([t,w]);
        }
    }
    let final_value=if stable{Some(b[b.len()-1]/a[n])}else{None};
    let direction=final_value.map_or(1.0,|y|if y<direct{-1.0}else{1.0});
    let peak=*steps.iter().max_by(|a,b|(direction*a[1]).total_cmp(&(direction*b[1]))).unwrap();
    let mut band=None;let mut settling=None;let mut overshoot=None;
    if let Some(y)=final_value{
        let delta=y-direct;
        if delta.abs()>1e-12 && y.is_finite(){
            let tol=0.05*delta.abs();band=Some(tol);
            let sign=delta.signum();
            let max=steps.iter().map(|p|(p[1]-y)*sign).fold(0.0,f64::max);
            // Проверяем последний участок, но конечная сетка не доказывает условие для всех t.
            let tail=steps.partition_point(|p|p[0]<0.9*horizon).min(count.saturating_sub(1));
            if steps[tail..].iter().all(|p|(p[1]-y).abs()<=tol*0.1){
                overshoot=Some(100.0*max/delta.abs());
                settling=match steps.iter().rposition(|p|(p[1]-y).abs()>tol){
                    None=>Some(0.0),Some(i) if i<count=>{
                        let left=(steps[i][1]-y).abs();let right=(steps[i+1][1]-y).abs();
                        let fraction=((left-tol)/(left-right)).clamp(0.0,1.0);
                        Some(steps[i][0]+(steps[i+1][0]-steps[i][0])*fraction)
                    },_=>None
                };
            }
        }
    }
    Ok(TimeResponse{step:steps,impulse:impulses,stable,final_value,band,settling,overshoot,peak,horizon,direct})
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn first_order(){
        let r=simulate(&Transfer{b:vec![1.0],a:vec![1.0,1.0]}).unwrap();
        assert!((r.settling.unwrap()-20.0_f64.ln()).abs()<0.01);
        assert!(r.overshoot.unwrap()<1e-8);
        assert!((r.impulse[0][1]-1.0).abs()<1e-12);
        assert!((r.step[0][1]).abs()<1e-12);
    }
    #[test] fn repeated_pole(){
        let r=simulate(&Transfer{b:vec![1.0],a:vec![1.0,2.0,1.0]}).unwrap();
        let p=r.step[100];assert!((p[1]-(1.0-(1.0+p[0])*(-p[0]).exp())).abs()<1e-8);
    }
    #[test] fn unstable(){
        let r=simulate(&Transfer{b:vec![1.0],a:vec![1.0,-1.0]}).unwrap();
        assert!(!r.stable && r.settling.is_none() && r.overshoot.is_none());
    }
    #[test] fn closed(){
        let tf=closed_loop(&[1.0],&[1.0,3.0,2.0],Pid{kp:2.0,ki:1.0,kd:4.0});
        assert_eq!(tf.b,vec![4.0,2.0,1.0]);assert_eq!(tf.a,vec![1.0,7.0,4.0,1.0]);
    }
    #[test] fn feedthrough(){
        let r=simulate(&Transfer{b:vec![1.0,2.0],a:vec![1.0,1.0]}).unwrap();
        assert_eq!(r.direct,1.0);assert_eq!(r.step[0][1],1.0);
        assert!((r.impulse[0][1]-1.0).abs()<1e-12);
    }
}

#[cfg(test)]
mod quality_tests{
    use super::*;
    #[test] fn oscillatory_reference(){
        let r=simulate(&Transfer{b:vec![1.0],a:vec![1.0,0.4,1.0]}).unwrap();
        let expected=100.0*(-std::f64::consts::PI*0.2/(1.0_f64-0.04).sqrt()).exp();
        assert!((r.overshoot.unwrap()-expected).abs()<0.1);
        assert!(r.settling.is_some());
    }
    #[test] fn negative_step_peak(){
        let r=simulate(&Transfer{b:vec![-1.0],a:vec![1.0,0.4,1.0]}).unwrap();
        assert!(r.peak[1]< -1.5);
        assert!(r.overshoot.unwrap()>50.0);
    }
    #[test] fn constant_step(){
        let r=simulate(&Transfer{b:vec![1.0,1.0],a:vec![1.0,1.0]}).unwrap();
        assert!(r.settling.is_none() && r.overshoot.is_none());
    }
}

#[cfg(test)]
mod multiscale_tests{
    use super::*;
    #[test] fn widely_separated_poles(){
        // W(s)=100/((s+1000)(s+0.1)), h(infinity)=1.
        let r=simulate(&Transfer{b:vec![100.0],a:vec![1.0,1000.1,100.0]}).unwrap();
        assert!(r.step.len()<=200001);
        assert!(r.step.windows(2).all(|p|p[0][0]<p[1][0]));
        assert!((r.step[1][0])<0.0001);
        let expected=20.0_f64.ln()/0.1;
        assert!((r.settling.unwrap()-expected).abs()<0.01);
        assert!(r.overshoot.unwrap()<1e-6);
        for p in r.step.iter().step_by(100){
            let exact=1.0-(1000.0*(-0.1*p[0]).exp()-0.1*(-1000.0*p[0]).exp())/999.9;
            assert!((p[1]-exact).abs()<1e-6);
        }
    }
}
