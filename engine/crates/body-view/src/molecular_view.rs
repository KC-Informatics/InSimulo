//! The view owns one small, content-addressed cache. Only a live parent can
//! accept a reply. JS cancels superseded I/O, and Rust checks it independently.
use body_core::gen::{
    cell_l5_organelles::Parent,
    molecular::{Frame, Library, Plan, View},
    skeletal_l5_sarcomere::Motion,
};
use body_core::math::V3;
use wasm_bindgen::prelude::*;

#[wasm_bindgen]
extern "C" {
    #[wasm_bindgen(js_name=kcMolecularRequest)]
    fn request(ticket: u32, metadata: bool);
}

#[derive(Default)]
pub struct Resident {
    ticket: u32,
    identity: Option<(u64, bool, String)>,
    cache: Option<Library>,
    plan: Option<Plan>,
    used: bool,
    pub error: Option<String>,
}

impl Resident {
    pub fn begin(&mut self) {
        self.used = false
    }
    pub fn end(&mut self) {
        if !self.used && self.identity.take().is_some() {
            self.plan = None;
            self.error = None;
            request(0, false);
        }
    }
    pub fn cancel(&mut self) {
        self.begin();
        self.end()
    }
    pub fn frame(
        &mut self,
        p: &Parent,
        site: V3,
        crista: bool,
        selection: &str,
        m: Motion,
        view: &View,
    ) -> Option<Frame> {
        self.used = true;
        if !self
            .identity
            .as_ref()
            .is_some_and(|key| key.0 == p.seed && key.1 == crista && key.2 == selection)
        {
            self.plan = None;
            self.identity = Some((p.seed, crista, selection.to_string()));
            self.error = None;
            self.ticket = self.ticket.wrapping_add(1).max(1);
            if let Some(lib) = &self.cache {
                match lib.plan(p, crista, selection) {
                    Ok(plan) => self.plan = Some(plan),
                    Err(e) => self.error = Some(e),
                }
            }
            // JS always returns before a reply, even on an HTTP cache hit.
            request(self.ticket, self.cache.is_none());
        }
        self.cache
            .as_ref()?
            .render(self.plan.as_ref()?, p, site, m, view)
    }
    pub fn bind(
        &mut self,
        ticket: u32,
        p: &Parent,
        manifest: &[u8],
        profiles: &[u8],
    ) -> Result<String, String> {
        let (seed, crista, selection) =
            self.identity.as_ref().ok_or("released molecular parent")?;
        if ticket != self.ticket || p.seed != *seed {
            return Err("superseded molecular request".into());
        }
        if self.cache.is_none() {
            self.cache = Some(Library::open(manifest, profiles)?)
        }
        let lib = self.cache.as_ref().unwrap();
        let plan = lib.plan(p, *crista, selection)?;
        let ids = lib.missing(&plan);
        self.plan = Some(plan);
        Ok(serde_json::json!(ids).to_string())
    }
    fn incoming(&mut self, ticket: u32, id: &str, bytes: &[u8]) -> Result<(), String> {
        if self.identity.is_none()
            || ticket != self.ticket
            || !self.plan.as_ref().is_some_and(|x| x.ids().contains(&id))
        {
            return Err("unexpected molecular bytes".into());
        }
        self.cache
            .as_mut()
            .ok_or("missing molecular manifest")?
            .install(id, bytes)?;
        Ok(())
    }
}
fn js_err(msg: String) -> JsValue {
    JsValue::from_str(&msg)
}
#[wasm_bindgen]
pub fn gen_molecular_bind(
    ticket: u32,
    manifest: &[u8],
    profiles: &[u8],
) -> Result<String, JsValue> {
    super::with_app(|a| {
        a.detail
            .as_mut()
            .ok_or("detail unloaded")?
            .molecular_bind(ticket, manifest, profiles)
    })
    .unwrap_or_else(|| Err("view unloaded".into()))
    .map_err(js_err)
}
#[wasm_bindgen]
pub fn gen_molecular_install(ticket: u32, id: &str, bytes: &[u8]) -> Result<(), JsValue> {
    super::with_app(|a| {
        a.detail
            .as_mut()
            .ok_or("detail unloaded")?
            .molecules
            .incoming(ticket, id, bytes)
    })
    .unwrap_or_else(|| Err("view unloaded".into()))
    .map_err(js_err)
}
#[wasm_bindgen]
pub fn gen_molecular_failed(ticket: u32, message: &str) {
    super::with_app(|a| {
        if let Some(d) = a.detail.as_mut() {
            if d.molecules.ticket == ticket && d.molecules.identity.is_some() {
                d.molecules.error = Some(message.chars().take(240).collect())
            }
        }
    });
}
/// Standalone worker-safe validation. Cannot populate the live cache.
#[wasm_bindgen]
pub struct MolecularWindow(Library);
#[wasm_bindgen]
impl MolecularWindow {
    #[wasm_bindgen(constructor)]
    pub fn new(manifest: &[u8], profiles: &[u8]) -> Result<MolecularWindow, JsValue> {
        Library::open(manifest, profiles).map(Self).map_err(js_err)
    }
    pub fn install(&mut self, id: &str, bytes: &[u8]) -> Result<Vec<u32>, JsValue> {
        self.0
            .install(id, bytes)
            .map(|n| n.map(|x| x as u32).to_vec())
            .map_err(js_err)
    }
    pub fn probe(&self, input: &str) -> Result<String, JsValue> {
        self.0.probe(input).map(|r| r.to_string()).map_err(js_err)
    }
}
