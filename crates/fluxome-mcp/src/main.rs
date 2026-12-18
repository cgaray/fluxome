//! `fluxome-mcp`: fluxome's analyses as Model Context Protocol tools, over
//! stdio.

mod context;
mod out;
mod schema;
mod server;
mod tools;

use std::path::PathBuf;
use std::process::ExitCode;

use rmcp::ServiceExt;

use crate::context::Context;
use crate::server::{Scope, Server};
use crate::tools::Toolset;

const HELP: &str = "\
fluxome-mcp: fluxome as a Model Context Protocol server, over stdio

Usage: fluxome-mcp [OPTIONS]

Options:
  --toolsets LIST   Only these toolsets, comma-separated: inspect, analyze,
                    design, context, write [env: FLUXOME_MCP_TOOLSETS]
  --read-only       Hide every tool that writes files [env: FLUXOME_MCP_READ_ONLY=1]
  --root DIR        Read and write files only inside DIR; relative paths
                    start there [env: FLUXOME_MCP_ROOT]
  --solver NAME     LP solver of this build [env: FLUXOME_SOLVER]
  --list-tools      Print the tools/list result for these options and exit
  -h, --help        Print this help
";

struct Options {
    scope: Scope,
    root: Option<PathBuf>,
    solver: Option<String>,
    list: bool,
}

fn parse(args: impl IntoIterator<Item = String>) -> Result<Option<Options>, String> {
    let env = |k: &str| std::env::var(k).ok().filter(|v| !v.is_empty());
    let mut toolsets = env("FLUXOME_MCP_TOOLSETS");
    let mut read_only = env("FLUXOME_MCP_READ_ONLY").is_some_and(|v| v != "0" && v != "false");
    let mut root = env("FLUXOME_MCP_ROOT").map(PathBuf::from);
    let mut solver = env("FLUXOME_SOLVER");
    let mut list = false;
    let mut args = args.into_iter();
    while let Some(a) = args.next() {
        let (flag, inline) = match a.split_once('=') {
            Some((f, v)) if f.starts_with("--") => (f.to_string(), Some(v.to_string())),
            _ => (a, None),
        };
        let mut value = || inline.clone().or_else(|| args.next()).ok_or_else(|| format!("{flag} needs a value"));
        match flag.as_str() {
            "-h" | "--help" => return Ok(None),
            "--toolsets" => toolsets = Some(value()?),
            "--read-only" => read_only = true,
            "--root" => root = Some(PathBuf::from(value()?)),
            "--solver" => solver = Some(value()?),
            "--list-tools" => list = true,
            other => return Err(format!("unknown option {other}; see --help")),
        }
    }
    let mut scope = Scope { read_only, ..Scope::default() };
    if let Some(list) = toolsets {
        scope.toolsets = list
            .split(',')
            .map(str::trim)
            .filter(|s| !s.is_empty())
            .map(|s| {
                Toolset::parse(s).ok_or_else(|| {
                    let all: Vec<&str> = Toolset::ALL.iter().map(|t| t.name()).collect();
                    format!("unknown toolset {s:?}; choose from {}", all.join(", "))
                })
            })
            .collect::<Result<_, _>>()?;
    }
    Ok(Some(Options { scope, root, solver, list }))
}

#[tokio::main]
async fn main() -> ExitCode {
    let options = match parse(std::env::args().skip(1)) {
        Ok(Some(o)) => o,
        Ok(None) => {
            print!("{HELP}");
            return ExitCode::SUCCESS;
        }
        Err(e) => {
            eprintln!("fluxome-mcp: {e}");
            return ExitCode::from(2);
        }
    };
    if let Some(name) = &options.solver {
        let set = name
            .parse::<fluxome::Solver>()
            .map_err(|e| e.to_string())
            .and_then(|s| fluxome::solver::set_default_solver(s).map_err(|e| e.to_string()));
        if let Err(e) = set {
            eprintln!("fluxome-mcp: --solver {name}: {e}");
            return ExitCode::from(2);
        }
    }
    let ctx = match Context::new(options.root) {
        Ok(c) => c,
        Err(e) => {
            eprintln!("fluxome-mcp: {e}");
            return ExitCode::from(2);
        }
    };
    let server = Server::new(&options.scope, ctx);
    if options.list {
        let tools: Vec<_> = server.tools().collect();
        println!("{}", serde_json::json!({ "tools": tools }));
        return ExitCode::SUCCESS;
    }
    let running = match server.serve(rmcp::transport::stdio()).await {
        Ok(r) => r,
        Err(e) => {
            eprintln!("fluxome-mcp: {e}");
            return ExitCode::FAILURE;
        }
    };
    match running.waiting().await {
        Ok(_) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("fluxome-mcp: {e}");
            ExitCode::FAILURE
        }
    }
}
