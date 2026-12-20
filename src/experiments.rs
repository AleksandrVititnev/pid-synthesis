use crate::Settings;
pub struct Example {pub label:&'static str,pub denominator:&'static str}
pub const EXAMPLES:[Example;6]=[
    Example{label:"Устойчивый, порядок 1",denominator:"1; 1"},
    Example{label:"Устойчивый, порядок 2",denominator:"1; 3; 2"},
    Example{label:"Устойчивый, порядок 3",denominator:"1; 6; 11; 6"},
    Example{label:"Неустойчивый, порядок 2",denominator:"1; -3; 2"},
    Example{label:"Неустойчивый, порядок 3",denominator:"1; 2.7; -0.88; 0.06"},
    Example{label:"Неустойчивый, порядок 4",denominator:"1; 12.7; 26.12; -8.74; 0.6"},
];
pub fn settings()->Settings{Settings{gain:2.0,phase_deg:45.0,c1:1.0,start:0.01,end:100.0,step:0.01,allow_negative:false}}
#[cfg(test)]
mod tests{
    use super::*;
    use crate::{parse,scan,roots,characteristic,eval};
    use num_complex::Complex64 as C;
    #[test] fn all_examples_have_candidates(){
        for (i,e) in EXAMPLES.iter().enumerate(){
            let a=parse(e.denominator).unwrap();
            assert_eq!(roots(&a).iter().all(|p|p.re<0.0),i<3);
            let r=scan(&[1.0],&a,settings()).unwrap();
            assert!(!r.candidates.is_empty(),"{}",e.label);
            assert_eq!(r.points.iter().filter(|p|p.status=="accepted").count(),r.candidates.len());
            for c in [r.candidates.iter().min_by(|a,b|a.upper.total_cmp(&b.upper)).unwrap(),
                      r.candidates.iter().min_by(|a,b|a.overshoot.total_cmp(&b.overshoot)).unwrap()]{
                assert!(roots(&characteristic(&[1.0],&a,c.pid)).iter().all(|p|p.re<0.0));
                let s=C::new(0.0,c.omega);
                let l=(c.pid.kp+c.pid.ki/s+c.pid.kd*s)/eval(&a,s);
                assert!((l-C::from_polar(0.5,-135_f64.to_radians())).norm()<1e-7);
            }
        }
    }
    #[test] fn rejected_coefficients_are_preserved(){
        let r=scan(&[1.0],&[1.0,3.0,2.0],settings()).unwrap();
        assert!(r.points.iter().any(|p|p.status=="negative_pid"&&p.pid.is_some()));
        assert_eq!(r.candidates.len(),9773);
    }
}

#[cfg(test)]
mod integration_tests{
    use super::*;
    use crate::{parse,scan,project::spectrum,stability::hurwitz,time_response::{simulate,closed_loop}};
    #[test] fn full_experiment_pipeline(){
        for e in EXAMPLES{
            let a=parse(e.denominator).unwrap();
            let scan=scan(&[1.0],&a,settings()).unwrap();
            for c in [scan.candidates.iter().min_by(|a,b|a.upper.total_cmp(&b.upper)).unwrap(),
                      scan.candidates.iter().min_by(|a,b|a.overshoot.total_cmp(&b.overshoot)).unwrap()]{
                let tf=closed_loop(&[1.0],&a,c.pid);
                let h=hurwitz(&tf.a).unwrap();
                assert!(h.poles.iter().all(|z|z.re<0.0),"{}",e.label);
                let sp=spectrum(&h.poles).unwrap();
                assert!((3.0/sp.eta-c.upper).abs()<1e-8*c.upper.max(1.0));
                let r=simulate(&tf).unwrap_or_else(|err|panic!("{}; ω={}: {}",e.label,c.omega,err));
                assert!(r.stable);
                assert!((r.final_value.unwrap()-1.0).abs()<1e-8);
                assert!(r.step.iter().all(|p|p[1].is_finite()));
            }
        }
    }
}
