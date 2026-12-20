use crate::{eval, roots, Pid};
use nalgebra::DMatrix;
use num_complex::Complex64 as C;

#[derive(Debug)]
pub struct Hurwitz {
    pub matrix: DMatrix<f64>,
    pub minors: Vec<f64>,
    pub stable: bool,
    pub uncertain: bool,
    pub poles: Vec<C>,
}
/// Нормировка на старший коэффициент сохраняет знак критерия.
/// Для плохо обусловленных миноров отдельно отмечается неопределённость.
pub fn hurwitz(a:&[f64])->Result<Hurwitz,String>{
    if a.len()<2 || a.len()>33 || a[0]==0.0 || a.iter().any(|v|!v.is_finite()){
        return Err("Для критерия Гурвица нужен полином порядка 1–32".into());
    }
    let n=a.len()-1;
    let p:Vec<_>=a.iter().map(|v|v/a[0]).collect();
    if p.iter().any(|v|!v.is_finite()){return Err("Ошибка нормировки полинома".into());}
    let matrix=DMatrix::from_fn(n,n,|i,j|{
        let k=2*j as isize+1-i as isize;
        if k>=0 && k<=n as isize{p[k as usize]}else{0.0}
    });
    let mut minors=Vec::with_capacity(n);
    let mut uncertain=false;
    for k in 1..=n{
        let block=matrix.view((0,0),(k,k)).into_owned();
        let d=block.clone().determinant();
        let mut normalized=block;
        for i in 0..k{
            let scale=(0..k).map(|j|normalized[(i,j)].abs()).fold(0.0,f64::max);
            if scale>0.0{for j in 0..k{normalized[(i,j)]/=scale;}}
        }
        let relative=normalized.determinant();
        if !d.is_finite() || !relative.is_finite() || relative.abs()<1e-12{uncertain=true;}
        minors.push(d);
    }
    let stable=!uncertain && minors.iter().all(|d|*d>0.0);
    Ok(Hurwitz{matrix,minors,stable,uncertain,poles:roots(a)})
}

#[derive(Clone,Copy,Debug)]
pub struct Crossing{pub omega:f64,pub margin:f64}
#[derive(Debug,Default)]
pub struct Margins{pub gain:Vec<Crossing>,pub phase:Vec<Crossing>,pub singular:bool}
fn open(b:&[f64],a:&[f64],pid:Pid,w:f64)->Option<C>{
    let s=C::new(0.0,w);
    let z=eval(b,s)/eval(a,s)*(pid.kp+pid.ki/s+pid.kd*s);
    (z.re.is_finite()&&z.im.is_finite()).then_some(z)
}
fn bisect<F:Fn(f64)->Option<f64>>(mut l:f64,mut h:f64,f:F)->Option<f64>{
    let mut fl=f(l)?;
    if fl==0.0{return Some(l.exp());}
    if f(h)?==0.0{return Some(h.exp());}
    for _ in 0..48{
        let m=(l+h)*0.5;let fm=f(m)?;
        if fm==0.0{return Some(m.exp());}
        if fl.signum()==fm.signum(){l=m;fl=fm;}else{h=m;}
    }
    Some(((l+h)*0.5).exp())
}
fn crosses(a:f64,b:f64)->bool{a==0.0||b==0.0||a.signum()!=b.signum()}
fn add(v:&mut Vec<Crossing>,w:f64,m:f64){
    if m.is_finite() && !v.last().is_some_and(|c|(c.omega/w-1.0).abs()<1e-7){
        v.push(Crossing{omega:w,margin:m});
    }
}
/// Классические запасы по пересечениям единичной окружности и отрицательной
/// вещественной полуоси. Конечная сетка не гарантирует обнаружение касаний.
pub fn margins(b:&[f64],a:&[f64],pid:Pid,start:f64,end:f64)->Result<Margins,String>{
    if !start.is_finite()||!end.is_finite()||start<=0.0||end<=start{
        return Err("Для запасов необходим положительный диапазон ненулевой ширины".into());
    }
    let mut out=Margins::default();
    let mut prev:Option<(f64,C)>=None;
    for i in 0..=8192{
        let x=start.ln()+(end.ln()-start.ln())*i as f64/8192.0;
        let Some(z)=open(b,a,pid,x.exp())else{out.singular=true;prev=None;continue;};
        if let Some((last,p))=prev{
            if crosses(p.norm()-1.0,z.norm()-1.0){
                if let Some(w)=bisect(last,x,|v|open(b,a,pid,v.exp()).map(|q|q.norm()-1.0)){
                    if let Some(q)=open(b,a,pid,w){
                        if (q.norm()-1.0).abs()<1e-6{
                            let phase=(q.arg().to_degrees()+360.0).rem_euclid(360.0)-180.0;
                            add(&mut out.phase,w,phase);
                        }else{out.singular=true;}
                    }
                }
            }
            if crosses(p.im,z.im){
                if let Some(w)=bisect(last,x,|v|open(b,a,pid,v.exp()).map(|q|q.im)){
                    if let Some(q)=open(b,a,pid,w){
                        if q.re<0.0 && q.im.abs()<=1e-7*q.norm(){
                            add(&mut out.gain,w,1.0/q.norm());
                        }
                    }
                }
            }
        }
        prev=Some((x,z));
    }
    Ok(out)
}
impl Margins {
    /// Проверяем все найденные пересечения, включая повторные.
    /// Отсутствие пересечения в конечном диапазоне не доказывает запас.
    pub fn warnings(&self, s: crate::Settings) -> Vec<String> {
        use crate::project::decimal;
        let mut notes = Vec::new();
        for (name, values, target, unit) in [
            ("Амплитудный", &self.gain, s.gain, ""),
            ("Фазовый", &self.phase, s.phase_deg, "°"),
        ] {
            match values.iter().min_by(|a,b| a.margin.total_cmp(&b.margin)) {
                None => notes.push(format!("{name} запас не подтверждён. В диапазоне нет обнаруженных пересечений.")),
                Some(c) if c.margin + 1e-9 * target.abs().max(1.0) < target => {
                    notes.push(format!("{name} запас {}{unit} ниже заданного {}{unit} при ω = {} рад/с.",
                        decimal(c.margin), decimal(target), decimal(c.omega)));
                }
                _ => {}
            }
        }
        if self.singular {
            notes.push("В диапазоне есть особые точки. Проверка запасов неполная.".into());
        }
        notes
    }
}

#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn stable_cubic(){
        let h=hurwitz(&[1.0,6.0,11.0,6.0]).unwrap();
        assert!(h.stable);
        for (actual,expected) in h.minors.iter().zip([6.0,60.0,360.0]){assert!((*actual-expected).abs()<1e-9);}
    }
    #[test] fn unstable_cubic(){assert!(!hurwitz(&[1.0,1.0,1.0,2.0]).unwrap().stable);}
    #[test] fn boundary(){assert!(hurwitz(&[1.0,0.0,1.0]).unwrap().uncertain);}
    #[test] fn negative_leading(){assert!(hurwitz(&[-1.0,-3.0,-2.0]).unwrap().stable);}
    #[test] fn gain_and_phase(){
        let m=margins(&[1.0],&[1.0,3.0,3.0,1.0],Pid{kp:8.0,ki:0.0,kd:0.0},0.01,100.0).unwrap();
        assert_eq!(m.gain.len(),1);assert_eq!(m.phase.len(),1);
        assert!((m.gain[0].margin-1.0).abs()<1e-6);
        assert!(m.phase[0].margin.abs()<1e-6 || (m.phase[0].margin.abs()-360.0).abs()<1e-6);
    }
    #[test] fn no_crossing(){
        let m=margins(&[1.0],&[1.0,1.0],Pid{kp:0.5,ki:0.0,kd:0.0},0.01,100.0).unwrap();
        assert!(m.gain.is_empty()&&m.phase.is_empty());
    }
}
