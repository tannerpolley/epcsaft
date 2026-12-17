#![forbid(unsafe_code)]

#[path = "check_architecture/source.rs"]
mod source;

use serde::Deserialize;
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs,
    path::{Path, PathBuf},
    process::{Command, ExitCode},
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

#[derive(Deserialize)]
struct Policy {
    root: PathBuf,
    allowed_edges: BTreeMap<String, Vec<String>>,
    fit_eq_allowlist: Vec<String>,
    fit_eq_forbidden: Vec<String>,
    surface_module: PathBuf,
    forbid_unsafe_crates: Vec<String>,
    no_foreign_crates: Vec<String>,
    #[serde(skip)]
    retired: Vec<String>,
}

impl Policy {
    fn read(path: &Path) -> Result<Self> {
        let yaml = fs::read_to_string(path)?;
        let rust = yaml.split_once("\nrust:").ok_or("missing rust block")?.1;
        // Deserialize one JSON value, leaving the following YAML sections untouched.
        let mut policy = Self::deserialize(&mut serde_json::Deserializer::from_str(rust))?;
        let names = yaml
            .split_once("\nnaming:")
            .ok_or("missing naming block")?
            .1
            .lines()
            .skip(1)
            .take_while(|line| line.is_empty() || line.starts_with(' '))
            .find_map(|line| line.trim().strip_prefix("retired:"))
            .ok_or("missing naming.retired")?;
        policy.retired = names
            .trim()
            .strip_prefix('[')
            .and_then(|s| s.strip_suffix(']'))
            .ok_or("expected retired token list")?
            .split(',')
            .map(|s| s.trim().to_ascii_lowercase())
            .collect();
        // Stage 3 has no native solver bridge. Keep these floors in force even
        // when inspecting a workspace with the earlier migration policy.
        policy.no_foreign_crates.push("epcsaft-eq".into());
        policy.forbid_unsafe_crates.push("epcsaft-py".into());
        Ok(policy)
    }
}

#[derive(Deserialize)]
struct Metadata {
    workspace_members: Vec<String>,
    packages: Vec<Package>,
    resolve: Resolve,
}
#[derive(Deserialize)]
struct Resolve {
    nodes: Vec<Node>,
}
#[derive(Deserialize)]
struct Node {
    id: String,
    dependencies: Vec<String>,
}
#[derive(Deserialize)]
struct Package {
    id: String,
    name: String,
    manifest_path: PathBuf,
    dependencies: Vec<Dependency>,
    targets: Vec<Target>,
    links: Option<String>,
}
#[derive(Deserialize)]
struct Target {
    src_path: PathBuf,
}
#[derive(Deserialize)]
struct Dependency {
    name: String,
    rename: Option<String>,
    path: Option<PathBuf>,
}

fn foreign(name: &str) -> bool {
    let name = name.replace('_', "-");
    name.ends_with("-sys")
        || name.ends_with("-ffi")
        || [
            "pyo3", "python", "cpython", "ipopt", "highs", "ceres", "mumps", "nlopt", "osqp",
            "libffi", "cxx", "bindgen", "libc", "lapack", "blas",
        ]
        .iter()
        .any(|prefix| name == *prefix || name.starts_with(&format!("{prefix}-")))
}

fn sources(dir: &Path, files: &mut Vec<PathBuf>) -> Result<()> {
    for entry in fs::read_dir(dir)? {
        let path = entry?.path();
        if path.is_dir() {
            sources(&path, files)?;
        } else if path.extension().is_some_and(|s| s == "rs") {
            files.push(path);
        }
    }
    Ok(())
}

fn check(root: &Path, policy: &Policy) -> Result<Vec<String>> {
    let output = Command::new(env::var_os("CARGO").unwrap_or_else(|| "cargo".into()))
        .args([
            "metadata",
            "--locked",
            "--all-features",
            "--format-version",
            "1",
        ])
        .current_dir(root)
        .output()?;
    if !output.status.success() {
        return Err(String::from_utf8_lossy(&output.stderr).into_owned().into());
    }
    let data: Metadata = serde_json::from_slice(&output.stdout)?;
    let graph: BTreeMap<_, _> = data
        .resolve
        .nodes
        .iter()
        .map(|n| (&n.id, &n.dependencies))
        .collect();
    let packages: BTreeMap<_, _> = data.packages.iter().map(|p| (&p.id, p)).collect();
    let mut errors = Vec::new();
    for pkg in data
        .packages
        .iter()
        .filter(|p| data.workspace_members.contains(&p.id))
    {
        let dir = pkg.manifest_path.parent().unwrap();
        let manifest = pkg.manifest_path.display();
        let Some(edges) = policy.allowed_edges.get(&pkg.name) else {
            errors.push(format!(
                "{manifest}:1: workspace: unclassified member {}",
                pkg.name
            ));
            continue;
        };
        let mut eq_names = vec!["epcsaft_eq".to_owned()];
        // Package.dependencies includes inactive optional, target-specific, build and dev edges.
        for dep in &pkg.dependencies {
            let name = &dep.name;
            if name == "epcsaft-eq"
                && let Some(alias) = &dep.rename
            {
                eq_names.push(alias.replace('-', "_"));
            }
            let linked = data.packages.iter().any(|p| {
                p.name == *name
                    && p.links.is_some()
                    && dep
                        .path
                        .as_ref()
                        .is_none_or(|path| p.manifest_path.starts_with(path))
            });
            let rule = if name == "epcsaft-oracle" {
                "reverse-oracle"
            } else if policy.allowed_edges.contains_key(name) && !edges.contains(name) {
                "dependency"
            } else if policy.no_foreign_crates.contains(&pkg.name) && (foreign(name) || linked) {
                "foreign-dependency"
            } else {
                continue;
            };
            let key = dep.rename.as_ref().unwrap_or(name);
            let line = fs::read_to_string(&pkg.manifest_path)?
                .lines()
                .position(|l| l.split('=').next().unwrap_or_default().trim() == key)
                .map_or(1, |i| i + 1);
            errors.push(format!(
                "{manifest}:{line}: {rule}: {} -> {name} ({key})",
                pkg.name
            ));
        }
        if policy.no_foreign_crates.contains(&pkg.name) {
            // Direct edges already have manifest diagnostics. Traverse their
            // external subgraphs, leaving each workspace member its own policy.
            let direct = graph[&pkg.id];
            let mut pending: Vec<_> = direct.iter().collect();
            let mut seen = BTreeSet::new();
            while let Some(id) = pending.pop() {
                if data.workspace_members.contains(id) || !seen.insert(id) {
                    continue;
                }
                let dep = packages[id];
                // Pounce's transitive platform declarations link no solver.
                // Rayon uses Cargo's links key to ensure a single Rust runtime.
                let system_types = pkg.name == "epcsaft-eq"
                    && dep.id.starts_with("registry+")
                    && matches!(
                        (dep.name.as_str(), dep.links.as_deref()),
                        ("libc" | "windows-sys", None) | ("rayon-core", Some("rayon-core"))
                    );
                if !direct.contains(id)
                    && !system_types
                    && (dep.links.is_some() || foreign(&dep.name))
                {
                    errors.push(format!(
                        "{manifest}:1: foreign-dependency: {} -> {} (transitive)",
                        pkg.name, dep.name
                    ));
                }
                pending.extend(graph[id]);
            }
        }
        let mut files = Vec::new();
        sources(&dir.join("src"), &mut files)?;
        files.sort();
        source::inspect(policy, pkg, &eq_names, &files, &mut errors)?;
    }
    Ok(errors)
}

fn run() -> Result<ExitCode> {
    let mut workspace = None;
    let mut yaml = None;
    let mut args = env::args_os().skip(1);
    while let Some(arg) = args.next() {
        let value = PathBuf::from(args.next().ok_or("missing option value")?);
        if arg == "--workspace-root" {
            workspace = Some(value)
        } else if arg == "--arch-yaml" {
            yaml = Some(value)
        } else {
            return Err("unknown option".into());
        }
    }
    let cwd = env::current_dir()?;
    let path = yaml
        .or_else(|| {
            cwd.ancestors()
                .chain(Path::new(env!("CARGO_MANIFEST_DIR")).ancestors())
                .map(|dir| dir.join("ARCHITECTURE.yaml"))
                .find(|p| p.is_file())
        })
        .ok_or("cannot locate ARCHITECTURE.yaml")?;
    let policy = Policy::read(&path)?;
    let root = workspace.unwrap_or_else(|| path.parent().unwrap().join(&policy.root));
    let errors = check(&root, &policy)?;
    if errors.is_empty() {
        println!("Rust architecture checks passed");
        Ok(ExitCode::SUCCESS)
    } else {
        for error in errors {
            eprintln!("{error}");
        }
        Ok(ExitCode::FAILURE)
    }
}

fn main() -> ExitCode {
    run().unwrap_or_else(|err| {
        eprintln!("check_architecture: {err}");
        ExitCode::FAILURE
    })
}
