#![cfg_attr(not(debug_assertions), windows_subsystem = "windows")]
use eframe::egui;
use egui_plot::{Line, Plot, PlotPoints, VLine, HLine, Legend};
use pid_synthesis::{parse, scan, Candidate, Settings, ScanPoint};
use pid_synthesis::frequency::{response, FrequencyPoint};
use std::time::Instant;
use pid_synthesis::project::{encode,decode,spectrum,validate,decimal};
use std::io::Write;
use pid_synthesis::experiments::{EXAMPLES, settings};
use pid_synthesis::stability::{hurwitz, margins, Hurwitz, Margins};
use pid_synthesis::resources::{memory, Memory};
use pid_synthesis::time_response::{simulate, closed_loop, polynomial, Transfer, TimeResponse};

#[derive(PartialEq, Eq, Clone, Copy)]
enum Tab { Frequency, Synthesis, Time, Comparison, Stability }

struct App {
    b: String, a: String, s: Settings,
    samples: Vec<ScanPoint>, preset: Option<usize>,
    result: Vec<Candidate>, frequency: Vec<Option<FrequencyPoint>>,
    original: Option<(Transfer,TimeResponse)>,
    optimized: Vec<(String,Transfer,TimeResponse)>, time_errors: Vec<String>,
    stability: Vec<(String,Result<Hurwitz,String>,Option<Result<Margins,String>>)>,
    memory_before: Option<Memory>, memory_after: Option<Memory>,
    export_path:String, export_status:String,
    project_path:String, project_status:String, export_kind:usize, log_frequency:bool,
    light_theme:bool, bundle_path:String, bundle_status:String,
    error: String, elapsed: f64, tab: Tab, revision: u64,
    calculated: Option<(String,String,Settings)>, log_time: bool,
}
impl Default for App {
    fn default() -> Self {
        Self { b:"1".into(), a:"1; 3; 2".into(),
            s:Settings{gain:2.0,phase_deg:45.0,c1:1.0,start:0.01,end:100.0,step:0.01,allow_negative:false},
            samples:vec![],preset:None,result:vec![],frequency:vec![],original:None,optimized:vec![],time_errors:vec![],stability:vec![],memory_before:None,memory_after:None,export_path:"synthesis.csv".into(),export_status:String::new(),project_path:"parameters.pid".into(),project_status:String::new(),export_kind:0,log_frequency:false,light_theme:false,bundle_path:"experiment".into(),bundle_status:String::new(),error:String::new(),elapsed:0.0,
            tab:Tab::Frequency,revision:0,calculated:None,log_time:false }
    }
}
/// Предлагаем последнее имя и существующую родительскую папку.
fn file_dialog(path:&str,title:&str,filter:&str,extension:&str)->rfd::FileDialog{
    let path=std::path::Path::new(path);
    let mut dialog=rfd::FileDialog::new().set_title(title).add_filter(filter,&[extension]);
    if let Some(parent)=path.parent().filter(|p|p.is_dir()){
        dialog=dialog.set_directory(parent);
    }
    if let Some(name)=path.file_name().and_then(|n|n.to_str()){
        dialog=dialog.set_file_name(name);
    }
    dialog
}
impl App {
    fn calculate(&mut self) {
        self.memory_before=memory();
        let t=Instant::now();
        self.bundle_status.clear();
        self.stability.clear();
        self.export_status.clear();self.samples.clear(); self.result.clear(); self.frequency.clear(); self.error.clear();
        self.original=None; self.optimized.clear(); self.time_errors.clear();
        self.calculated=None; self.revision=self.revision.wrapping_add(1);
        let input=validate(&self.b,&self.a,self.s).and_then(|_|parse(&self.b)).and_then(|b|parse(&self.a).map(|a|(b,a)));
        match input {
            Ok((b,a)) => {
                self.calculated=Some((self.b.clone(),self.a.clone(),self.s));
                match response(&b,&a,self.s.start,self.s.end,1000) {
                    Ok(v)=>self.frequency=v,
                    Err(e)=>self.error=e,
                }
                match scan(&b,&a,self.s) {
                    Ok(v)=>{self.samples=v.points;self.result=v.candidates;if self.result.is_empty(){self.error="Допустимые устойчивые решения не найдены".into();}},
                    Err(e)=>self.error=e,
                }
                self.stability.push(("Исходный объект".into(),hurwitz(&a),None));
                let tf=Transfer{b:b.clone(),a:a.clone()};
                match simulate(&tf){
                    Ok(r)=>self.original=Some((tf,r)),
                    Err(e)=>self.time_errors.push(format!("Исходный объект: {e}")),
                }
                let (t,o)=self.best();
                let selected=[("min t",t.map(|c|c.pid)),("min σ",o.map(|c|c.pid))];
                for (label,pid) in selected{
                    if let Some(pid)=pid{
                        let tf=closed_loop(&b,&a,pid);
                        self.stability.push((label.into(),hurwitz(&tf.a),Some(margins(&b,&a,pid,self.s.start,self.s.end))));
                        match simulate(&tf){
                            Ok(r)=>self.optimized.push((label.into(),tf,r)),
                            Err(e)=>self.time_errors.push(format!("{label}: {e}")),
                        }
                    }
                }
            }
            Err(e)=>self.error=e,
        }
        self.elapsed=t.elapsed().as_secs_f64();
        self.memory_after=memory();
    }
    fn save_project(&self)->Result<(),String>{
        let data=encode(&self.b,&self.a,self.s)?;
        std::fs::write(&self.project_path,data).map_err(|e|e.to_string())
    }
    fn load_project(&mut self)->Result<(),String>{
        let file=std::fs::File::open(&self.project_path).map_err(|e|e.to_string())?;
        use std::io::Read;
        let mut data=String::new();
        file.take(65537).read_to_string(&mut data).map_err(|e|e.to_string())?;
        if data.len()>65536{return Err("Файл параметров слишком большой".into());}
        let (b,a,s)=decode(&data)?;
        self.b=b;self.a=a;self.s=s;self.preset=None;
        self.calculate();
        Ok(())
    }
    fn results_current(&self)->bool{
        self.calculated.as_ref().is_some_and(|(b,a,s)|b==&self.b && a==&self.a &&
            s.allow_negative == self.s.allow_negative && [s.gain,s.phase_deg,s.c1,s.start,s.end,s.step]==[self.s.gain,self.s.phase_deg,self.s.c1,self.s.start,self.s.end,self.s.step])
    }
    fn export_selected(&self)->Result<(),String>{
        if !self.results_current(){return Err("Выполните расчёт для текущих параметров".into());}
        self.export_data(self.export_kind,&self.export_path)
    }
    fn export_data(&self,kind:usize,path:&str)->Result<(),String>{
        if kind==0{return self.export_csv(path);}
        let number=|v:f64|if v.is_finite(){v.to_string()}else{String::new()};
        let opt=|v:Option<f64>|v.map_or(String::new(),number);
        let mut out=Vec::<u8>::new();
        let result:std::io::Result<()>= (||{
            match kind{
                1=>{
                    writeln!(out,"omega;real;imag;amplitude;phase_deg;db")?;
                    for p in self.frequency.iter().flatten(){
                        writeln!(out,"{};{};{};{};{};{}",p.omega,p.real,p.imag,p.amplitude,number(p.phase_deg),number(p.db))?;
                    }
                }
                2=>{
                    writeln!(out,"system;t;step;impulse_regular")?;
                    for (name,r) in self.responses(){
                        for (h,w) in r.step.iter().zip(&r.impulse){
                            writeln!(out,"{};{};{};{}",name,h[0],h[1],w[1])?;
                        }
                    }
                }
                _=>{
                    writeln!(out,"system;stable;omega;kp;ki;kd;t_min;t_max;overshoot_est;settling;overshoot_actual;final_value;eta;gamma;mu;stiffness;direct;elapsed_s;working_set_bytes;peak_working_set_bytes")?;
                    let (t,o)=self.best();
                    for (name,r) in self.responses(){
                        let c=match name{"min t"=>t,"min σ"=>o,_=>None};
                        let sp=self.stability.iter().find(|(label,_,_)|label==name).and_then(|(_,h,_)|h.as_ref().ok()).and_then(|h|spectrum(&h.poles));
                        let mut fields=vec![name.to_owned(),r.stable.to_string()];
                        fields.extend([c.map(|c|c.omega),c.map(|c|c.pid.kp),c.map(|c|c.pid.ki),c.map(|c|c.pid.kd),c.map(|c|c.lower),c.map(|c|c.upper),c.map(|c|c.overshoot),r.settling,r.overshoot,r.final_value,sp.map(|s|s.eta),sp.map(|s|s.gamma),sp.map(|s|s.mu),sp.map(|s|s.stiffness),Some(r.direct),Some(self.elapsed)].into_iter().map(opt));
                        fields.push(self.memory_after.map_or(String::new(),|m|m.current.to_string()));
                        fields.push(self.memory_after.map_or(String::new(),|m|m.peak.to_string()));
                        writeln!(out,"{}",fields.join(";"))?;
                    }
                }
            }
            Ok(())
        })();
        result.map_err(|e|e.to_string())?;
        std::fs::write(path,out).map_err(|e|e.to_string())
    }
    fn export_bundle(&self)->Result<(),String>{
        if !self.results_current()||self.samples.is_empty(){return Err("Выполните расчёт синтеза для текущих параметров".into());}
        let path=std::path::Path::new(&self.bundle_path);
        // Не перезаписываем существующую папку эксперимента.
        std::fs::create_dir(path).map_err(|e|format!("Не удалось создать новую папку: {e}"))?;
        let result=(||{
            std::fs::write(path.join("parameters.pid"),encode(&self.b,&self.a,self.s)?).map_err(|e|e.to_string())?;
            for (i,name) in ["synthesis.csv","frequency.csv","time.csv","summary.csv"].iter().enumerate(){
                let file=path.join(name);
                self.export_data(i,file.to_str().ok_or("Некорректный путь")?)?;
            }
            let mut notes=String::new();
            notes.push_str(&format!("Расчёт, версия {}\nВремя: {} с\nДопустимых решений: {} из {}\n",env!("CARGO_PKG_VERSION"),decimal(self.elapsed),self.result.len(),self.samples.len()));
            notes.push_str(&format!("Отрицательные коэффициенты разрешены: {}\nμ = |Im(sк)|/η, η = −max Re(s) по всем полюсам. Спектральные оценки приближённые.\n",self.s.allow_negative));
            if !self.error.is_empty(){notes.push_str(&format!("Синтез: {}\n",self.error));}
            for e in &self.time_errors{notes.push_str(&format!("{e}\n"));}
            for (label,h,m) in &self.stability{
                notes.push_str(&format!("\n{label}\n"));
                match h{
                    Ok(h)=>{notes.push_str(&format!("Гурвиц: stable={}, uncertain={}\n",h.stable,h.uncertain));for z in &h.poles{notes.push_str(&format!("Полюс: {} + ({})j\n",decimal(z.re),decimal(z.im)));}}
                    Err(e)=>notes.push_str(&format!("{e}\n"))
                }
                if let Some(m)=m{
                    match m{
                        Ok(m)=>{
                            for note in m.warnings(self.s) {
                                notes.push_str(&format!("Внимание: {note}\n"));
                            }
                            for c in &m.gain{notes.push_str(&format!("Амплитудный запас {} при ω={}\n",decimal(c.margin),decimal(c.omega)));}
                            for c in &m.phase{notes.push_str(&format!("Фазовый запас {}° при ω={}\n",decimal(c.margin),decimal(c.omega)));}
                        }
                        Err(e)=>notes.push_str(&format!("{e}\n"))
                    }
                }
            }
            std::fs::write(path.join("notes.txt"),notes).map_err(|e|e.to_string())
        })();
        result.map_err(|e:String|format!("{e}. Папка могла сохраниться частично."))
    }
    fn responses(&self)->Vec<(&str,&TimeResponse)>{
        let mut rows=Vec::new();
        if let Some((_,r))=&self.original{rows.push(("Исходный объект",r));}
        for (label,_,r) in &self.optimized{rows.push((label.as_str(),r));}
        rows
    }
    fn export_csv(&self,path:&str)->Result<(),String>{
        if self.samples.is_empty(){return Err("Сначала выполните расчёт синтеза".into());}
        let file=std::fs::File::create(path).map_err(|e|e.to_string())?;
        let mut out=std::io::BufWriter::new(file);
        writeln!(out,"omega;kp;ki;kd;status;t_min;t_max;overshoot").map_err(|e|e.to_string())?;
        let mut accepted=self.result.iter();
        for p in &self.samples{
            let (kp,ki,kd)=p.pid.map_or((String::new(),String::new(),String::new()),|v|(v.kp.to_string(),v.ki.to_string(),v.kd.to_string()));
            let (lo,hi,os)=if p.status=="accepted"{
                let v=accepted.next().ok_or("Несогласованность результатов")?;
                (v.lower.to_string(),v.upper.to_string(),v.overshoot.to_string())
            }else{(String::new(),String::new(),String::new())};
            writeln!(out,"{};{};{};{};{};{};{};{}",p.omega,kp,ki,kd,p.status,lo,hi,os).map_err(|e|e.to_string())?;
        }
        out.flush().map_err(|e|e.to_string())
    }
    fn best(&self) -> (Option<&Candidate>,Option<&Candidate>) {
        (self.result.iter().min_by(|a,b|a.upper.total_cmp(&b.upper)),
         self.result.iter().min_by(|a,b|a.overshoot.total_cmp(&b.overshoot)))
    }
    fn results(&self,ui:&mut egui::Ui) {
        let (Some(t),Some(o))=self.best() else {return;};
        ui.heading("Результаты оптимизации");
        if let Some((_,_,s)) = &self.calculated {
            for (label,_,analysis) in &self.stability {
                match analysis {
                    Some(Ok(m)) => for note in m.warnings(*s) {
                        ui.colored_label(ui.visuals().warn_fg_color, format!("{label} — {note}"));
                    },
                    Some(Err(err)) => { ui.colored_label(ui.visuals().warn_fg_color, format!("{label} — {err}")); }
                    None => {}
                }
            }
        }
        ui.small("t min, t max и σ — спектральные оценки. Фактические значения см. в сравнении откликов.");
        egui::Grid::new("results_table").striped(true).num_columns(3).spacing([8.0,6.0]).show(ui,|ui|{
            ui.strong("Показатель");ui.strong("min t");ui.strong("min σ");ui.end_row();
            for (label,x,y) in [
                ("ω, рад/с",t.omega,o.omega),("Kп",t.pid.kp,o.pid.kp),
                ("Kи",t.pid.ki,o.pid.ki),("Kд",t.pid.kd,o.pid.kd),
                ("t min, с",t.lower,o.lower),("t max, с",t.upper,o.upper),
                ("σ оц, %",t.overshoot,o.overshoot)] {
                ui.label(label);ui.monospace(decimal(x));ui.monospace(decimal(y));ui.end_row();
            }
        });
    }
    fn stability_grid(&self,ui:&mut egui::Ui){
        ui.heading("Проверка устойчивости");
        ui.small("Матрица Гурвица построена для нормированного характеристического полинома. Почти нулевые миноры требуют дополнительной проверки.");
        if self.stability.is_empty(){ui.label("Выполните расчёт.");}
        for (label,h,m) in &self.stability{
            ui.group(|ui|{
                ui.heading(label);
                match h{
                    Ok(h)=>{
                        ui.label(if h.uncertain{"Критерий Гурвица: неопределённый результат / возможная граница"}else if h.stable{"Критерий Гурвица: устойчива"}else{"Критерий Гурвица: не устойчива асимптотически"});
                        if let Some(s)=spectrum(&h.poles){
                            ui.small("μ = ωк/η. Частота ωк берётся у ближайшей комплексной пары, η — по всем полюсам.");
                            ui.label(format!("η = {}; γ = {}; μ = {}; γ/η = {}",decimal(s.eta),decimal(s.gamma),decimal(s.mu),decimal(s.stiffness)));
                        }
                        let spectral=h.poles.iter().all(|z|z.re.is_finite()&&z.im.is_finite()&&z.re < -1e-9);
                        ui.label(if spectral{"По полюсам: устойчива"}else{"По полюсам: нет подтверждения асимптотической устойчивости"});
                        Plot::new(("poles",label,self.revision)).height(220.0).data_aspect(1.0)
                            .x_axis_label("Re(s)").y_axis_label("Im(s)").show(ui,|p|{
                            p.vline(VLine::new(0.0).color(egui::Color32::GRAY));
                            p.hline(HLine::new(0.0).color(egui::Color32::GRAY));
                            let points:Vec<[f64;2]>=h.poles.iter().filter(|z|z.re.is_finite()&&z.im.is_finite()).map(|z|[z.re,z.im]).collect();
                            p.points(egui_plot::Points::new(points).radius(5.0_f32).color(egui::Color32::LIGHT_BLUE));
                        });
                        egui::CollapsingHeader::new("Полюса и матрица Гурвица").id_salt((label,"matrix")).default_open(true).show(ui,|ui|{
                            egui::Grid::new((label,"poles_table")).striped(true).show(ui,|ui|{
                                ui.strong("№");ui.strong("Re(s)");ui.strong("Im(s)");ui.end_row();
                                for (i,z) in h.poles.iter().enumerate(){
                                    ui.label((i+1).to_string());ui.monospace(decimal(z.re));ui.monospace(decimal(z.im));ui.end_row();
                                }
                            });
                            ui.label("Матрица Гурвица");
                            egui::ScrollArea::horizontal().id_salt((label,"matrix_scroll")).show(ui,|ui|{
                                egui::Grid::new((label,"matrix_table")).striped(true).show(ui,|ui|{
                                    for i in 0..h.matrix.nrows(){
                                        for j in 0..h.matrix.ncols(){ui.monospace(decimal(h.matrix[(i,j)]));}
                                        ui.end_row();
                                    }
                                });
                            });
                            egui::Grid::new((label,"minors")).striped(true).show(ui,|ui|{
                                ui.strong("Минор");ui.strong("Определитель");ui.end_row();
                                for (i,d) in h.minors.iter().enumerate(){
                                    ui.label(format!("Δ{}",i+1));ui.monospace(decimal(*d));ui.end_row();
                                }
                            });
                        });
                    }
                    Err(e)=>{ui.label(e);}
                }
                if let Some(m)=m{
                    ui.separator();ui.strong("Классические запасы разомкнутой системы W(s)R(s)");
                    if let Some((_,_,s))=&self.calculated{
                        ui.label(format!("Задано: λ = {}; φ = {}°; диапазон ω: {}–{} рад/с",decimal(s.gain),decimal(s.phase_deg),decimal(s.start),decimal(s.end)));
                    }
                    match m{
                        Ok(m)=>{
                            if let Some((_,_,s)) = &self.calculated {
                                for note in m.warnings(*s) {
                                    ui.colored_label(ui.visuals().warn_fg_color, note);
                                }
                            }
                            egui::Grid::new((label,"margins")).striped(true).show(ui,|ui|{
                                ui.strong("Запас");ui.strong("ω, рад/с");ui.strong("Значение");ui.end_row();
                                for c in &m.gain{
                                    ui.label("Амплитудный");ui.monospace(decimal(c.omega));ui.monospace(format!("{} ({} дБ)",decimal(c.margin),decimal(20.0*c.margin.log10())));ui.end_row();
                                }
                                for c in &m.phase{
                                    ui.label("Фазовый");ui.monospace(decimal(c.omega));ui.monospace(format!("{}°",decimal(c.margin)));ui.end_row();
                                }
                            });
                            ui.small("Численная проверка по сетке: возможны пропущенные касания и пересечения вне диапазона. Запасы сами по себе не доказывают устойчивость.");
                        }
                        Err(e)=>{ui.label(e);}
                    }
                }
            });
            ui.add_space(8.0);
        }
    }
    fn time_grid(&self,ui:&mut egui::Ui){
        for e in &self.time_errors {ui.colored_label(egui::Color32::LIGHT_RED,e);}
        if let Some((tf,r))=&self.original {
            transfer_label(ui,"W(s)",tf);
            metrics(ui,r);
            if ui.available_width()>=600.0{
                ui.columns(2,|cols|{
                    time_plot(&mut cols[0],("step",self.revision),"Переходная характеристика",r,false);
                    time_plot(&mut cols[1],("impulse",self.revision),"Импульсная характеристика",r,true);
                });
            }else{
                time_plot(ui,("step",self.revision),"Переходная характеристика",r,false);
                time_plot(ui,("impulse",self.revision),"Импульсная характеристика",r,true);
            }
        }else{ui.label("Нет данных временного расчёта.");}
    }
    fn comparison(&self,ui:&mut egui::Ui){
        for e in &self.time_errors {ui.colored_label(egui::Color32::LIGHT_RED,e);}
        let rows=self.responses();
        if !rows.is_empty(){
            ui.heading("Сводная таблица показателей качества");
            egui::Grid::new("quality_summary").striped(true).show(ui,|ui|{
                ui.strong("Система");ui.strong("h(∞)");ui.strong("tу, с");ui.strong("σ, %");ui.end_row();
                for (name,r) in rows{
                    ui.label(name);ui.label(optional(r.final_value));ui.label(optional(r.settling));ui.label(optional(r.overshoot));ui.end_row();
                }
            });
        }
        if self.optimized.is_empty(){ui.label("Нет рассчитанных замкнутых систем.");return;}
        let (t,o)=self.best();
        for (label,tf,r) in &self.optimized{
            ui.group(|ui|{
                ui.heading(label);
                let candidate=if label=="min t"{t}else{o};
                if let Some(c)=candidate{
                    transfer_label(ui,"R(s)",&Transfer{b:vec![c.pid.kd,c.pid.kp,c.pid.ki],a:vec![1.0,0.0]});
                    ui.label(format!("Спектральные оценки: t min = {}; t max = {} с; σ оц = {}%",decimal(c.lower),decimal(c.upper),decimal(c.overshoot)));
                }
                transfer_label(ui,"Wз(s)",tf);
                metrics(ui,r);
                time_plot(ui,("closed",label,self.revision),"Переходная характеристика",r,false);
            });
        }
        ui.heading("Сравнение переходных характеристик");
        Plot::new(("comparison",self.revision)).height(300.0).x_axis_label("t, с").legend(Legend::default()).show(ui,|p|{
            if let Some((_,r))=&self.original{
                if r.stable {p.line(Line::new(PlotPoints::from(r.step.clone())).name("Исходный объект"));}
            }
            for (label,_,r) in &self.optimized{
                p.line(Line::new(PlotPoints::from(r.step.clone())).name(label.as_str()));
            }
        });
        if self.original.as_ref().is_some_and(|(_,r)|!r.stable){
            ui.small("Неустойчивый исходный объект показан отдельно на вкладке временных характеристик, чтобы не скрывать масштаб устойчивых откликов.");
        }
    }
    fn frequency_grid(&self,ui:&mut egui::Ui) {
        let charts:[(&str,&str,fn(&FrequencyPoint)->f64,bool);6]=[
            ("real","ВЧХ | P(ω)",|p|p.real,false),
            ("imag","МЧХ | Q(ω)",|p|p.imag,false),
            ("amplitude","АЧХ | A(ω)",|p|p.amplitude,false),
            ("phase","ФЧХ | φ, °",|p|p.phase_deg,false),
            ("db","ЛАЧХ | L, дБ",|p|p.db,true),
            ("logphase","ЛФЧХ | φ, °",|p|p.phase_deg,true),
        ];
        let cols=if ui.available_width()>=600.0 {2} else {1};
        for chunk in charts.chunks(cols) {
            ui.columns(chunk.len(),|columns| {
                for (cell,(id,label,f,log)) in columns.iter_mut().zip(chunk.iter().copied()) {
                    let mut segments=Vec::new(); let mut current=Vec::new();
                    for point in &self.frequency {
                        if let Some(p)=point {
                            let y=f(p);
                            if y.is_finite() {
                                current.push([if log {p.omega.log10()}else{p.omega},y]);
                                continue;
                            }
                        }
                        if !current.is_empty(){segments.push(std::mem::take(&mut current));}
                    }
                    if !current.is_empty(){segments.push(current);}
                    chart(cell,(id,self.revision),label,if log {"lg(ω / рад/с)"} else {"ω, рад/с"},segments,None);
                }
            });
            ui.add_space(8.0);
        }
    }
    fn synthesis_grid(&self,ui:&mut egui::Ui) {
        let charts:[(&str,&str,fn(&Candidate)->f64,bool);3]=[
            ("lower","Нижняя оценка времени, с",|c|c.lower,true),
            ("upper","Верхняя оценка времени, с",|c|c.upper,true),
            ("overshoot","Оценка перерегулирования, %",|c|c.overshoot,false),
        ];
        let (t,o)=self.best();
        let x=|w:f64|if self.log_frequency{w.log10()}else{w};
        let axis=if self.log_frequency{"lg(ω / рад/с)"}else{"ω, рад/с"};
        let opt=t.zip(o).map(|(t,o)|(x(t.omega),x(o.omega)));
        ui.label("Коэффициенты регулятора по всем вычислимым частотам (включая отклонённые варианты)");
        let coefficients:[(&str,fn(&pid_synthesis::Pid)->f64);2]=[("Kп",|p|p.kp),("Kд",|p|p.kd)];
        let cols=if ui.available_width()>=600.0 {2} else {1};
        for chunk in coefficients.chunks(cols){
            ui.columns(chunk.len(),|columns|{
                for (cell,(name,get)) in columns.iter_mut().zip(chunk.iter().copied()){
                    let mut segments=Vec::new();let mut current=Vec::new();
                    for p in &self.samples{
                        if let Some(pid)=p.pid{current.push([x(p.omega),get(&pid)]);}
                        else if !current.is_empty(){segments.push(std::mem::take(&mut current));}
                    }
                    if !current.is_empty(){segments.push(current);}
                    chart(cell,("all_coeff",name,self.revision,self.log_frequency),name,axis,segments,opt);
                }
            });
        }
        ui.label("Спектральные оценки только для допустимых устойчивых систем");
        let step=self.calculated.as_ref().map_or(self.s.step,|(_,_,s)|s.step);
        let cols=if ui.available_width()>=600.0 {2} else {1};
        for chunk in charts.chunks(cols) {
            ui.columns(chunk.len(),|columns|{
                for (cell,(id,label,f,is_time)) in columns.iter_mut().zip(chunk.iter().copied()) {
                    let log=self.log_time && is_time;
                    let mut segments=Vec::new();let mut current:Vec<[f64;2]>=Vec::new();
                    let mut previous:Option<f64>=None;
                    for c in &self.result {
                        if previous.is_some_and(|p|c.omega-p>step*1.5) && !current.is_empty() {
                            segments.push(std::mem::take(&mut current));
                        }
                        previous=Some(c.omega);
                        let y=f(c);let y=if log {y.log10()}else{y};
                        if y.is_finite(){current.push([x(c.omega),y]);}
                        else if !current.is_empty(){segments.push(std::mem::take(&mut current));}
                    }
                    if !current.is_empty(){segments.push(current);}
                    let label=if log {format!("{label} (lg)")}else{label.to_owned()};
                    chart(cell,(id,self.revision,log,self.log_frequency),&label,axis,segments,opt);
                }
            });
            ui.add_space(8.0);
        }
    }
}

fn transfer_label(ui:&mut egui::Ui,name:&str,tf:&Transfer){
    ui.horizontal(|ui|{
        ui.label(format!("{name} ="));
        ui.vertical_centered(|ui|{
            ui.label(polynomial(&tf.b));
            ui.separator();
            ui.label(polynomial(&tf.a));
        });
    });
}
fn optional(x:Option<f64>)->String{x.map_or("не определено".into(),decimal)}

#[cfg(test)]
mod display_tests{
    use super::decimal;
    #[test]
    fn decimal_notation(){
        assert_eq!(decimal(360.0),"360");
        assert_eq!(decimal(0.00000012),"1.2 × 10⁻⁷");
        assert_eq!(decimal(2.23408e-26),"2.23408 × 10⁻²⁶");
        assert_eq!(decimal(-0.000001),"-1 × 10⁻⁶");
        assert_eq!(decimal(f64::from_bits(1)),"4.940656 × 10⁻³²⁴");
        assert_eq!(decimal(0.00001),"0.00001");
        assert_eq!(decimal(-0.0),"0");
        assert_eq!(decimal(1.25),"1.25");
        assert_eq!(decimal(1e12),"1 × 10¹²");
    }
}
fn metrics(ui:&mut egui::Ui,r:&TimeResponse){
    ui.label(if r.stable{"Устойчивая система"}else{"Нет асимптотической устойчивости"});
    ui.label(format!("h(∞): {}; tу, с: {}; σ, %: {}",optional(r.final_value),optional(r.settling),optional(r.overshoot)));
    let (min_dt,max_dt)=r.step.windows(2).map(|p|p[1][0]-p[0][0]).fold((f64::INFINITY,0.0_f64),|(lo,hi),v|(lo.min(v),hi.max(v)));
    ui.small(format!("Численная оценка: шаг от {} до {} с; горизонт {} с; точек {}",decimal(min_dt),decimal(max_dt),decimal(r.horizon),r.step.len()));
    if r.stable && r.settling.is_none(){ui.small("Время установления не подтверждено на расчётном интервале или нулевой диапазон изменения.");}
}
fn time_plot(ui:&mut egui::Ui,id:impl std::hash::Hash,label:&str,r:&TimeResponse,impulse:bool){
    ui.group(|ui|{
        ui.strong(label);
        if impulse && r.direct!=0.0{ui.small(format!("Дополнительно присутствует δ(t) с коэффициентом {}",decimal(r.direct)));}
        let points=if impulse{&r.impulse}else{&r.step};
        Plot::new(id).height(240.0).width(ui.available_width()).x_axis_label("t, с").show(ui,|p|{
            p.line(Line::new(PlotPoints::from(points.clone())));
            if !impulse{
                if let (Some(y),Some(d))=(r.final_value,r.band){
                    p.hline(HLine::new(y+d).color(egui::Color32::GRAY));
                    p.hline(HLine::new(y-d).color(egui::Color32::GRAY));
                }
                if let Some(t)=r.settling{p.vline(VLine::new(t).color(egui::Color32::LIGHT_GREEN).name("tу"));}
                if r.stable {p.points(egui_plot::Points::new(vec![r.peak]).radius(4.0_f32).color(egui::Color32::LIGHT_RED).name("Экстремум в направлении отклика"));}
            }
        });
    });
}
/// Графики автоматически масштабируются по данным, без принудительного включения нуля.
fn chart(ui:&mut egui::Ui,id:impl std::hash::Hash,label:&str,x:&str,
         segments:Vec<Vec<[f64;2]>>,opt:Option<(f64,f64)>) {
    ui.group(|ui|{
        ui.strong(label);
        Plot::new(id).height(210.0).width(ui.available_width())
            .x_axis_label(x).show(ui,|p|{
                for segment in segments {
                    let points:PlotPoints=segment.into();
                    p.line(Line::new(points).color(egui::Color32::from_rgb(90,170,240)));
                }
                if let Some((t,o))=opt {
                    p.vline(VLine::new(t).color(egui::Color32::from_rgb(90,200,120)).name("min t"));
                    p.vline(VLine::new(o).color(egui::Color32::from_rgb(245,170,80)).name("min σ"));
                }
            });
    });
}
impl eframe::App for App {
    fn update(&mut self,ctx:&egui::Context,_:&mut eframe::Frame) {
        egui::TopBottomPanel::top("header").show(ctx,|ui|{
            ui.heading("Частотно-аналитический синтез ПИД-регулятора");
            ui.horizontal(|ui|{
                ui.label(format!("Версия {} — частотно-аналитический синтез",env!("CARGO_PKG_VERSION")));
                if ui.checkbox(&mut self.light_theme,"Светлая тема").changed(){
                    ctx.set_visuals(if self.light_theme{egui::Visuals::light()}else{egui::Visuals::dark()});
                }
                if ui.button("Сбросить масштаб графиков").clicked(){self.revision=self.revision.wrapping_add(1);}
            });
        });
        egui::SidePanel::left("parameters").resizable(true).default_width(330.0).min_width(290.0).show(ctx,|ui|{
            egui::ScrollArea::vertical().show(ui,|ui|{
                ui.heading("Исходные данные");
                let mut picked=None;
                egui::ComboBox::from_id_salt("experiment_presets")
                    .selected_text(self.preset.map_or("Выбрать пример",|i|EXAMPLES[i].label))
                    .show_ui(ui,|ui|{
                        for (i,e) in EXAMPLES.iter().enumerate(){
                            if ui.selectable_label(self.preset==Some(i),e.label).clicked(){picked=Some(i);}
                        }
                    });
                if let Some(i)=picked{
                    self.preset=Some(i);self.b="1".into();self.a=EXAMPLES[i].denominator.into();self.s=settings();
                }
                ui.small("Выбор примера заполняет параметры; затем выполните расчёт.");
                egui::Grid::new("input_grid").num_columns(2).spacing([8.0,8.0]).show(ui,|ui|{
                    ui.label("B(s)");ui.add(egui::TextEdit::singleline(&mut self.b).desired_width(140.0));ui.end_row();
                    ui.label("A(s)");ui.add(egui::TextEdit::singleline(&mut self.a).desired_width(140.0));ui.end_row();
                    for (name,value) in [("Запас по амплитуде",&mut self.s.gain),("Запас по фазе, °",&mut self.s.phase_deg),("c₁",&mut self.s.c1),("Начальная ω, рад/с",&mut self.s.start),("Конечная ω, рад/с",&mut self.s.end),("Шаг, рад/с",&mut self.s.step)] {
                        ui.label(name);ui.add(egui::DragValue::new(value).speed(0.01));ui.end_row();
                    }
                });
                ui.small("Коэффициенты — от старшей степени, через ; или пробел.");
                ui.checkbox(&mut self.s.allow_negative,"Разрешить отрицательные коэффициенты ПИД");
                ui.small("Для синтеза нужны степень B < степени A и конечное ненулевое W(0).");
                if ui.button("Выполнить расчёт").clicked(){self.calculate();}
                if !self.error.is_empty(){ui.colored_label(egui::Color32::LIGHT_RED,&self.error);}
                if let Some((b,a,s))=&self.calculated {
                    if s.allow_negative != self.s.allow_negative || b!=&self.b || a!=&self.a || [s.gain,s.phase_deg,s.c1,s.start,s.end,s.step]!=[self.s.gain,self.s.phase_deg,self.s.c1,self.s.start,self.s.end,self.s.step] {
                        ui.label("Параметры изменены. Выполните расчёт повторно.");
                    }
                }
                ui.separator();
                ui.label(format!("Время: {} с",decimal(self.elapsed)));
                ui.label(format!("Допустимых решений: {} из {}",self.result.len(),self.samples.len()));
                if !self.samples.is_empty(){
                    for (key,label) in [("negative_pid","Отрицательные коэффициенты"),("unstable_or_boundary","Неустойчивость / граница"),("undefined","Неопределённые значения")]{
                        ui.label(format!("{label}: {}",self.samples.iter().filter(|p|p.status==key).count()));
                    }
                }
                if let Some(m)=self.memory_after{
                    ui.label(format!("Рабочий набор после расчёта: {} МиБ",decimal(m.current as f64/1048576.0)));
                    ui.label(format!("Пик за жизнь процесса: {} МиБ",decimal(m.peak as f64/1048576.0)));
                    if let Some(b)=self.memory_before{
                        ui.label(format!("Изменение рабочего набора: {} МиБ",decimal((m.current as f64-b.current as f64)/1048576.0)));
                    }
                }else if self.calculated.is_some(){ui.small("Данные о памяти недоступны.");}
                self.results(ui);
                ui.separator();
                ui.collapsing("Файл параметров",|ui|{
                    ui.text_edit_singleline(&mut self.project_path);
                    ui.horizontal(|ui|{
                        if ui.button("Сохранить…").clicked(){
                            if let Some(path)=file_dialog(&self.project_path,"Сохранить параметры","Параметры PID","pid").save_file(){
                                self.project_path=path.to_string_lossy().into_owned();
                                self.project_status=match self.save_project(){Ok(())=>format!("Сохранено: {}",self.project_path),Err(e)=>e};
                            }
                        }
                        if ui.button("Загрузить…").clicked(){
                            if let Some(path)=file_dialog(&self.project_path,"Загрузить параметры","Параметры PID","pid").pick_file(){
                                self.project_path=path.to_string_lossy().into_owned();
                                self.project_status=match self.load_project(){Ok(())=>"Параметры загружены".into(),Err(e)=>e};
                            }
                        }
                    });
                    ui.label(&self.project_status);
                });
                ui.label("Экспорт результатов (CSV)");
                let kinds=["Частотный перебор","Частотные характеристики","Временные характеристики","Итоговые показатели"];
                egui::ComboBox::from_id_salt("export_kind").selected_text(kinds[self.export_kind]).show_ui(ui,|ui|{
                    for (i,label) in kinds.iter().enumerate(){
                        if ui.selectable_label(self.export_kind==i,*label).clicked(){
                            self.export_kind=i;self.export_path=["synthesis.csv","frequency.csv","time.csv","summary.csv"][i].into();
                        }
                    }
                });
                ui.text_edit_singleline(&mut self.export_path);
                if ui.add_enabled(self.results_current() && match self.export_kind{0=>!self.samples.is_empty(),1=>!self.frequency.is_empty(),_=>self.original.is_some()||!self.optimized.is_empty()},egui::Button::new("Сохранить CSV…")).clicked(){
                    if let Some(path)=file_dialog(&self.export_path,"Сохранить результаты","Таблица CSV","csv").save_file(){
                        self.export_path=path.to_string_lossy().into_owned();
                        self.export_status=match self.export_selected(){
                            Ok(())=>format!("Сохранено: {}",self.export_path),
                            Err(e)=>format!("Ошибка: {e}"),
                        };
                    }
                }
                ui.small("Путь относительно рабочей папки или абсолютный. Существующий файл будет перезаписан.");
                ui.label(&self.export_status);
                ui.separator();
                ui.collapsing("Пакет эксперимента",|ui|{
                    ui.text_edit_singleline(&mut self.bundle_path);
                    if ui.button("Выбрать родительскую папку…").clicked(){
                        let current=std::path::Path::new(&self.bundle_path);
                        let name=current.file_name().and_then(|n|n.to_str()).unwrap_or("experiment").to_owned();
                        let mut dialog=rfd::FileDialog::new().set_title("Выберите папку для размещения эксперимента");
                        if let Some(parent)=current.parent().filter(|p|p.is_dir()){
                            dialog=dialog.set_directory(parent);
                        }
                        if let Some(folder)=dialog.pick_folder(){
                            self.bundle_path=folder.join(name).to_string_lossy().into_owned();
                        }
                    }
                    if ui.add_enabled(self.results_current()&&!self.samples.is_empty(),egui::Button::new("Сохранить весь эксперимент")).clicked(){
                        self.bundle_status=match self.export_bundle(){Ok(())=>format!("Сохранено: {}",self.bundle_path),Err(e)=>e};
                    }
                    ui.small("Выберите родительскую папку и задайте имя новой папки эксперимента. Существующая папка не перезаписывается.");
                    ui.label(&self.bundle_status);
                });
            });
        });
        egui::CentralPanel::default().show(ctx,|ui|{
            ui.horizontal_wrapped(|ui|{
                ui.selectable_value(&mut self.tab,Tab::Frequency,"Частотные характеристики");
                ui.selectable_value(&mut self.tab,Tab::Synthesis,"Синтез");
                ui.selectable_value(&mut self.tab,Tab::Time,"Временные");
                ui.selectable_value(&mut self.tab,Tab::Comparison,"Сравнение систем");
                ui.selectable_value(&mut self.tab,Tab::Stability,"Устойчивость");
            });
            if let Some((b,a,s))=&self.calculated{
                ui.label(format!("Расчёт: B(s) = [{}]; A(s) = [{}]; λ = {}; φ = {}°; c₁ = {}",b,a,decimal(s.gain),decimal(s.phase_deg),decimal(s.c1)));
                if !self.results_current(){ui.colored_label(egui::Color32::from_rgb(210,140,40),"Показаны результаты предыдущего расчёта");}
            }
            ui.separator();
            if self.tab==Tab::Synthesis {
                ui.horizontal(|ui|{
                    ui.checkbox(&mut self.log_time,"Логарифм времени");
                    ui.checkbox(&mut self.log_frequency,"Логарифм частоты");
                    ui.colored_label(egui::Color32::from_rgb(90,200,120),"min t");
                    ui.colored_label(egui::Color32::from_rgb(245,170,80),"min σ");
                });
            }
            egui::ScrollArea::vertical().id_salt("charts_scroll").show(ui,|ui|{
                match self.tab {
                    Tab::Frequency if !self.frequency.is_empty()=>self.frequency_grid(ui),
                    Tab::Synthesis if !self.samples.is_empty()=>self.synthesis_grid(ui),
                    Tab::Time=>self.time_grid(ui),
                    Tab::Comparison=>self.comparison(ui),
                    Tab::Stability=>self.stability_grid(ui),
                    _=>{ui.label("Нет данных для построения графиков. Выполните расчёт.");}
                }
            });
        });
    }
}
fn main()->eframe::Result {
    let options=eframe::NativeOptions{viewport:egui::ViewportBuilder::default().with_inner_size([1280.0,800.0]),..Default::default()};
    eframe::run_native("PID synthesis",options,Box::new(|_|Ok(Box::new(App::default()))))
}
