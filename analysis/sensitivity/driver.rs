use std::io::{self, BufRead, Write};
use body_core::{research::ResearchEngine,living_body::step_string};
fn main() {
    let data = |s:&str| std::fs::read_to_string(format!("Offline/inputs/research/{s}.json")).unwrap();
    let engine = ResearchEngine::from_json_with_odes(&data("research_graph"),&data("signatures_and_drugs"),Some(&data("ode_bridges"))).unwrap();
    for line in io::stdin().lock().lines(){
        match step_string(&engine,&line.unwrap()){
            Ok(x)=>println!("{}",x),
            Err(e)=>println!("{}",serde_json::json!({"error":e}))
        }
        io::stdout().flush().unwrap();
    }
}
