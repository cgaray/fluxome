//! The MCP handler: which tools a caller sees, and checks before running one.

use std::sync::Arc;

use rmcp::model::{
    CallToolRequestParams, CallToolResponse, CallToolResult, ContentBlock, Implementation, InitializeResult, ListToolsResult,
    PaginatedRequestParams, ServerCapabilities, Tool, ToolAnnotations,
};
use rmcp::service::RequestContext;
use rmcp::{ErrorData as McpError, RoleServer, ServerHandler};
use serde_json::{Map, Value};

use crate::context::Context;
use crate::out;
use crate::tools::{TOOLS, ToolDef, Toolset};

/// The largest result returned, in bytes of JSON (about 15k tokens).
pub const MAX_RESPONSE: usize = 60_000;

/// What a caller may see and call.
#[derive(Clone, Debug)]
pub struct Scope {
    pub toolsets: Vec<Toolset>,
    pub read_only: bool,
}

impl Default for Scope {
    fn default() -> Self {
        Scope { toolsets: Toolset::ALL.to_vec(), read_only: false }
    }
}

impl Scope {
    pub fn allows(&self, t: &ToolDef) -> bool {
        self.toolsets.contains(&t.toolset) && (t.read_only() || !self.read_only)
    }
}

struct Enabled {
    def: &'static ToolDef,
    tool: Tool,
}

#[derive(Clone)]
pub struct Server {
    tools: Arc<Vec<Enabled>>,
    instructions: Arc<String>,
    ctx: Arc<Context>,
}

/// The `tools/list` entry of a tool.
pub fn listing(def: &ToolDef) -> Tool {
    let annotations = ToolAnnotations::new()
        .read_only(def.read_only())
        // writes only make new files
        .destructive(false)
        .open_world(false);
    let mut tool = Tool::new(def.name, def.description, (def.schema)());
    tool.annotations = Some(annotations);
    tool
}

impl Server {
    pub fn new(scope: &Scope, ctx: Context) -> Server {
        let tools: Vec<Enabled> =
            TOOLS.iter().filter(|d| scope.allows(d)).map(|def| Enabled { def, tool: listing(def) }).collect();
        let instructions = instructions(&tools);
        Server { tools: Arc::new(tools), instructions: Arc::new(instructions), ctx: Arc::new(ctx) }
    }

    pub fn tools(&self) -> impl Iterator<Item = &Tool> {
        self.tools.iter().map(|e| &e.tool)
    }
}

/// Server instructions naming only the tools a caller can call.
fn instructions(tools: &[Enabled]) -> String {
    let mut s = String::from("Constraint-based metabolic modeling on local model files (SBML, COBRA JSON, COBRA .mat).\n");
    for set in Toolset::ALL {
        let names: Vec<&str> = tools.iter().filter(|e| e.def.toolset == set).map(|e| e.def.name).collect();
        if !names.is_empty() {
            s += &format!("- To {}: {}.\n", set.purpose(), names.join(", "));
        }
    }
    if tools.iter().any(|e| e.tool.input_schema.get("properties").is_some_and(|p| p.get("objective").is_some())) {
        s += "Model edits apply to that call only: objective {reaction: coefficient} replaces the objective; \
              bounds {reaction: [lower, upper]}; knockouts lists genes or reactions to remove first.\n";
    }
    s += "Fluxes are mmol/gDW/h. Long lists are sorted and capped by limit; an *_omitted count says how many were left out.";
    if !tools.iter().any(|e| e.def.toolset == Toolset::Write) {
        s += " This server cannot write files.";
    }
    s
}

/// Rejects keys the schema does not list and values outside its stated
/// ranges, before any file is read.
pub fn check_args(schema: &Map<String, Value>, args: &Map<String, Value>) -> Result<(), String> {
    let props = schema.get("properties").and_then(Value::as_object).cloned().unwrap_or_default();
    let unknown: Vec<&str> = args.keys().map(String::as_str).filter(|k| !props.contains_key(*k)).collect();
    if !unknown.is_empty() {
        let allowed: Vec<&str> = props.keys().map(String::as_str).collect();
        return Err(format!("unknown argument {}; allowed: {}", unknown.join(", "), allowed.join(", ")));
    }
    for (k, v) in args {
        let Some(p) = props.get(k) else { continue };
        let bound = |name: &str| p.get(name).and_then(Value::as_f64);
        if let Some(x) = v.as_f64()
            && (bound("minimum").is_some_and(|lo| x < lo) || bound("maximum").is_some_and(|hi| x > hi))
        {
            return Err(format!("{k} = {x} is out of range [{}, {}]", fmt(bound("minimum")), fmt(bound("maximum"))));
        }
        if let Some(a) = v.as_array() {
            let n = a.len() as f64;
            if bound("minItems").is_some_and(|lo| n < lo) || bound("maxItems").is_some_and(|hi| n > hi) {
                return Err(format!(
                    "{k} has {} items; expected {} to {}",
                    a.len(),
                    fmt(bound("minItems")),
                    fmt(bound("maxItems"))
                ));
            }
        }
    }
    Ok(())
}

fn fmt(x: Option<f64>) -> String {
    x.map_or("…".into(), |x| x.to_string())
}

fn text_result(text: String, error: bool) -> CallToolResponse {
    let content = vec![ContentBlock::text(text)];
    if error { CallToolResult::error(content) } else { CallToolResult::success(content) }.into()
}

/// Runs a tool on already-checked arguments: a compact JSON result, or an
/// error the caller can act on.
pub fn run(def: &ToolDef, ctx: &Context, args: Map<String, Value>) -> Result<String, String> {
    let mut v = (def.run)(ctx, Value::Object(args))?;
    out::strip(&mut v);
    let text = v.to_string();
    if text.len() > MAX_RESPONSE {
        return Err(format!(
            "the result is {} KB, over this server's {} KB limit; ask for less with limit, fewer ids or fewer points",
            text.len() / 1000,
            MAX_RESPONSE / 1000
        ));
    }
    Ok(text)
}

impl ServerHandler for Server {
    fn get_info(&self) -> InitializeResult {
        InitializeResult::new(ServerCapabilities::builder().enable_tools().build())
            .with_server_info(Implementation::new("fluxome", env!("CARGO_PKG_VERSION")))
            .with_instructions(self.instructions.as_str())
    }

    async fn list_tools(
        &self,
        _request: Option<PaginatedRequestParams>,
        _context: RequestContext<RoleServer>,
    ) -> Result<ListToolsResult, McpError> {
        Ok(ListToolsResult::with_all_items(self.tools().cloned().collect()))
    }

    fn get_tool(&self, name: &str) -> Option<Tool> {
        self.tools.iter().find(|e| e.def.name == name).map(|e| e.tool.clone())
    }

    async fn call_tool(
        &self,
        request: CallToolRequestParams,
        _context: RequestContext<RoleServer>,
    ) -> Result<CallToolResponse, McpError> {
        let Some(e) = self.tools.iter().find(|e| e.def.name == request.name) else {
            return Err(McpError::invalid_params(format!("unknown tool {:?}", request.name), None));
        };
        let def = e.def;
        let args = request.arguments.unwrap_or_default();
        if let Err(msg) = check_args(&e.tool.input_schema, &args) {
            return Ok(text_result(msg, true));
        }
        let ctx = self.ctx.clone();
        let result = tokio::task::spawn_blocking(move || run(def, &ctx, args))
            .await
            .map_err(|e| McpError::internal_error(format!("tool panicked: {e}"), None))?;
        Ok(match result {
            Ok(text) => text_result(text, false),
            Err(msg) => text_result(msg, true),
        })
    }
}
