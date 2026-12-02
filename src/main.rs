#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]
use eframe::egui;
use egui_plot::{Plot, Line, PlotPoints};
use pid_synthesis::{parse, sweep, Settings, Candidate};
use std::time::Instant;

struct App { b:String,a:String,s:Settings, result:Vec<Candidate>, error:String, elapsed:f64 }
impl Default for App { fn default()->Self { Self{b:"1".into(),a:"1; 3; 2".into(),s:Settings{gain:2.0,phase_deg:45.0,c1:1.0,start:0.01,end:100.0,step:0.01},result:vec![],error:String::new(),elapsed:0.0} } }
impl eframe::App for App {
    fn update(&mut self,ctx:&egui::Context,_:&mut eframe::Frame) {
        egui::CentralPanel::default().show(ctx,|ui| {
            egui::ScrollArea::vertical().show(ui,|ui| {
                ui.heading("Частотно-аналитический синтез ПИД-регулятора");
                ui.label("Прототип 0.1 — спектральный расчёт");
                ui.label("B(s), коэффициенты от старшей степени"); ui.text_edit_singleline(&mut self.b);
                ui.label("A(s), коэффициенты от старшей степени"); ui.text_edit_singleline(&mut self.a);
                for (name,value) in [("Запас по амплитуде",&mut self.s.gain),("Запас по фазе, °",&mut self.s.phase_deg),("c₁",&mut self.s.c1),("Начальная частота",&mut self.s.start),("Конечная частота",&mut self.s.end),("Шаг",&mut self.s.step)] {
                    ui.horizontal(|ui| {ui.label(name);ui.add(egui::DragValue::new(value).speed(0.01));});
                }
                if ui.button("Выполнить расчёт").clicked() {
                    let t=Instant::now(); self.result.clear(); self.error.clear();
                    match parse(&self.b).and_then(|b|parse(&self.a).and_then(|a|sweep(&b,&a,self.s))) {
                        Ok(v)=>{self.result=v;if self.result.is_empty(){self.error="Допустимые устойчивые решения не найдены".into();}}, Err(e)=>self.error=e
                    }
                    self.elapsed=t.elapsed().as_secs_f64();
                }
                ui.label(&self.error); ui.label(format!("Время расчёта: {:.4} с; решений: {}",self.elapsed,self.result.len()));
                for (label,best) in [("Минимум верхней оценки времени",self.result.iter().min_by(|a,b|a.upper.total_cmp(&b.upper))),("Минимум оценки перерегулирования",self.result.iter().min_by(|a,b|a.overshoot.total_cmp(&b.overshoot)))] {
                    if let Some(c)=best {ui.separator();ui.heading(label);ui.label(format!("ω = {:.5}; Kп = {:.5}; Kи = {:.5}; Kд = {:.5}\nt min = {:.5}; t max = {:.5}; σ оц = {:.5}%",c.omega,c.pid.kp,c.pid.ki,c.pid.kd,c.lower,c.upper,c.overshoot));}
                }
                if !self.result.is_empty() {
                    for (id,label,f) in [("upper","Верхняя оценка времени", (|c:&Candidate|c.upper) as fn(&Candidate)->f64),("lower","Нижняя оценка времени",(|c:&Candidate|c.lower)),("overshoot","Оценка перерегулирования",(|c:&Candidate|c.overshoot)),("kp","Kп",(|c:&Candidate|c.pid.kp)),("kd","Kд",(|c:&Candidate|c.pid.kd))] {
                        ui.label(label); let points:PlotPoints=self.result.iter().map(|c|[c.omega,f(c)]).collect();
                        Plot::new(id).height(180.0).show(ui,|p|{p.line(Line::new(points));});
                    }
                }
            });
        });
    }
}
fn main()->eframe::Result { eframe::run_native("PID synthesis",eframe::NativeOptions::default(),Box::new(|_|Ok(Box::new(App::default())))) }
