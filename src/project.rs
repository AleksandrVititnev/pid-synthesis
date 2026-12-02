use crate::{parse, Settings};
use num_complex::Complex64 as C;

pub fn validate(b:&str,a:&str,s:Settings)->Result<(),String>{
    let b=parse(b)?;let a=parse(a)?;
    if a.len()<2 || a.len()>32 || b.len()>=a.len(){return Err("Требуется строго правильный объект порядка 1–31".into());}
    if [s.gain,s.phase_deg,s.c1,s.start,s.end,s.step].iter().any(|v|!v.is_finite())
        || s.gain<=0.0 || s.c1<=0.0 || s.start<=0.0 || s.end<s.start || s.step<=0.0
        || ((s.end-s.start)/s.step).floor()+1.0>200_000.0 {
        return Err("Некорректные параметры частотного поиска (не более 200000 точек)".into());
    }
    Ok(())
}
pub fn encode(b:&str,a:&str,s:Settings)->Result<String,String>{
    validate(b,a,s)?;
    let coeff=|v:&str|->Result<String,String>{Ok(parse(v)?.iter().map(|v|v.to_string()).collect::<Vec<_>>().join("; "))};
    Ok(format!("PID-SYNTHESIS-1\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n{}\n",
        coeff(b)?,coeff(a)?,s.gain,s.phase_deg,s.c1,s.start,s.end,s.step))
}
pub fn decode(content:&str)->Result<(String,String,Settings),String>{
    let lines:Vec<_>=content.lines().collect();
    if lines.len()!=9 || lines[0].trim()!="PID-SYNTHESIS-1"{return Err("Неизвестный формат файла параметров".into());}
    let read=|i:usize|lines[i].trim().replace(',',".").parse::<f64>().map_err(|_|"Некорректное число в файле".to_string());
    let s=Settings{gain:read(3)?,phase_deg:read(4)?,c1:read(5)?,start:read(6)?,end:read(7)?,step:read(8)?};
    validate(lines[1],lines[2],s)?;
    Ok((lines[1].into(),lines[2].into(),s))
}
#[derive(Clone,Copy,Debug)]
pub struct Spectrum{pub eta:f64,pub gamma:f64,pub mu:f64,pub stiffness:f64}
/// Те же определения и пороги, что в алгоритме синтеза.
pub fn spectrum(poles:&[C])->Option<Spectrum>{
    if poles.is_empty() || poles.iter().any(|z|!z.re.is_finite()||!z.im.is_finite()||z.re>=-1e-9){return None;}
    let eta=poles.iter().map(|z|-z.re).fold(f64::INFINITY,f64::min);
    let gamma=poles.iter().map(|z|-z.re).fold(0.0,f64::max);
    let mu=poles.iter().filter(|z|z.im.abs()>1e-8).max_by(|a,b|a.re.total_cmp(&b.re)).map_or(0.0,|z|z.im.abs()/(-z.re));
    Some(Spectrum{eta,gamma,mu,stiffness:gamma/eta})
}
#[cfg(test)]
mod tests{
    use super::*;
    #[test] fn roundtrip(){
        let s=crate::experiments::settings();
        let (b,a,t)=decode(&encode("1","1; 3; 2",s).unwrap()).unwrap();
        assert_eq!(b,"1");assert_eq!(a,"1; 3; 2");assert_eq!(t.step,s.step);assert_eq!(t.gain,s.gain);
    }
    #[test] fn malformed(){
        assert!(decode("PID-SYNTHESIS-1\n1").is_err());
        let mut s=crate::experiments::settings();s.step=0.0;
        assert!(encode("1","1; 1",s).is_err());
    }
    #[test] fn spectral_values(){
        let s=spectrum(&[C::new(-1.0,2.0),C::new(-1.0,-2.0),C::new(-4.0,0.0)]).unwrap();
        assert_eq!([s.eta,s.gamma,s.mu,s.stiffness],[1.0,4.0,2.0,4.0]);
        assert!(spectrum(&[C::new(0.0,1.0)]).is_none());
    }
}

/// Компактная математическая запись только для отображения.
/// В файлах данных сохраняются исходные числовые значения.
pub fn decimal(v:f64)->String{
    if !v.is_finite(){return "не определено".into();}
    if v==0.0{return "0".into();}
    if v.abs()<0.00001 || v.abs()>=1_000_000.0{
        // Форматирование Rust устойчиво даже для субнормальных f64.
        let scientific=format!("{v:.6e}");
        if let Some((mantissa,exponent))=scientific.split_once('e'){
            let mantissa=mantissa.trim_end_matches('0').trim_end_matches('.');
            let superscript:String=exponent.chars().map(|c|match c{
                '-'=>'⁻','+'=>'⁺','0'=>'⁰','1'=>'¹','2'=>'²','3'=>'³','4'=>'⁴',
                '5'=>'⁵','6'=>'⁶','7'=>'⁷','8'=>'⁸','9'=>'⁹',_=>c
            }).collect();
            return format!("{mantissa} × 10{superscript}");
        }
    }
    let s=format!("{v:.6}");
    s.trim_end_matches('0').trim_end_matches('.').to_owned()
}
