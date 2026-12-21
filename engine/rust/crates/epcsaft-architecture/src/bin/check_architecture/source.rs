use super::{Package, Policy, Result, TOOL};
use proc_macro2::Span;
use std::{
    collections::BTreeSet,
    fs,
    path::{Path, PathBuf},
};
use syn::{
    ext::IdentExt,
    spanned::Spanned,
    visit::{self, Visit},
    *,
};

fn test_item(item: &Item) -> bool {
    macro_rules! attrs {
        ($($kind:ident),*) => {match item {
            $(Item::$kind(i) => test_only(&i.attrs),)*
            _ => false,
        }}
    }
    attrs!(
        Const,
        Enum,
        ExternCrate,
        Fn,
        ForeignMod,
        Impl,
        Macro,
        Mod,
        Static,
        Struct,
        Trait,
        TraitAlias,
        Type,
        Union,
        Use
    )
}

// Follow Rust's foo.rs and foo/mod.rs conventions, including inline parents.
fn modules(items: &[Item], dir: &Path, test: bool, edges: &mut Vec<(PathBuf, bool)>) {
    for item in items {
        let Item::Mod(m) = item else { continue };
        let test = test || test_item(item);
        let base = dir.join(m.ident.unraw().to_string());
        if let Some((_, items)) = &m.content {
            modules(items, &base, test, edges);
        } else {
            let path = m.attrs.iter().find_map(|attr| match &attr.meta {
                Meta::NameValue(n) if n.path.is_ident("path") => match &n.value {
                    Expr::Lit(ExprLit {
                        lit: Lit::Str(s), ..
                    }) => Some(dir.join(s.value())),
                    _ => None,
                },
                _ => None,
            });
            let file = base.with_extension("rs");
            edges.push((
                path.unwrap_or_else(|| {
                    if file.exists() {
                        file
                    } else {
                        base.join("mod.rs")
                    }
                }),
                test,
            ));
        }
    }
}

pub(super) fn inspect(
    policy: &Policy,
    pkg: &Package,
    eq_names: &[String],
    files: &[PathBuf],
    errors: &mut Vec<String>,
) -> Result<()> {
    let mut parsed = Vec::new();
    let mut children = BTreeSet::new();
    for file in files {
        let ast = syn::parse_file(&fs::read_to_string(file)?)
            .map_err(|e| format!("{}:{}: syntax: {e}", file.display(), e.span().start().line))?;
        let root = pkg.targets.iter().any(|t| t.src_path == *file);
        let dir = if root || file.ends_with("mod.rs") {
            file.parent().unwrap().to_owned()
        } else {
            file.with_extension("")
        };
        let mut edges = Vec::new();
        modules(&ast.items, &dir, false, &mut edges);
        children.extend(edges.iter().map(|(path, _)| path.clone()));
        parsed.push((file, ast, root, edges));
    }
    // Keep unreferenced files under inspection. Only exclude descendants
    // reachable exclusively through test declarations.
    let mut active = BTreeSet::new();
    for (file, _, root, _) in &parsed {
        if *root || !children.contains(*file) {
            active.insert((*file).clone());
        }
    }
    loop {
        let before = active.len();
        for (file, _, _, edges) in &parsed {
            if active.contains(*file) {
                active.extend(
                    edges
                        .iter()
                        .filter(|(_, test)| !test)
                        .map(|(path, _)| path.clone()),
                );
            }
        }
        if active.len() == before {
            break;
        }
    }
    parsed.retain(|(file, ast, _, _)| active.contains(*file) && !test_only(&ast.attrs));
    let mut aliases = Vec::new();
    if pkg.name == "epcsaft-fit" {
        let mut imports = Imports::default();
        for (_, ast, _, _) in &parsed {
            imports.visit_file(ast);
        }
        imports.resolve(&mut aliases, eq_names);
    }
    for (file, ast, root, _) in parsed {
        let relative = file.strip_prefix(pkg.manifest_path.parent().unwrap())?;
        let mut checker = Checker {
            policy,
            eq_names,
            aliases: &aliases,
            file,
            errors,
            forbid: pkg.name == TOOL || policy.forbid_unsafe_crates.contains(&pkg.name),
            lower: policy.no_foreign_crates.contains(&pkg.name),
            props: pkg.name == "epcsaft-props"
                && !Path::new(&pkg.name)
                    .join(relative)
                    .starts_with(&policy.surface_module),
            fit: pkg.name == "epcsaft-fit",
            production: pkg.name != TOOL,
            thresholds: pkg.name != "epcsaft-core"
                || (relative != Path::new("src/numerical_policy.rs")
                    && relative != Path::new("src/physical_constants.rs")),
        };
        if root && checker.forbid && !ast.attrs.iter().any(|a| lint(&a.meta, "forbid")) {
            checker.report(
                Span::call_site(),
                "unsafe-root",
                "missing #![forbid(unsafe_code)]",
            );
        }
        if root && !checker.forbid {
            for a in &ast.attrs {
                if override_lint(&a.meta) {
                    checker.report(a.span(), "unsafe-root", "crate-wide unsafe override");
                }
            }
        }
        if checker.fit || checker.props {
            let mut imports = Imports::default();
            imports.visit_file(&ast);
            for (path, _, span) in imports.0 {
                checker.path(&path, span);
            }
        }
        checker.visit_file(&ast);
    }
    Ok(())
}

fn lint(a: &Meta, level: &str) -> bool {
    matches!(a,Meta::List(list) if list.path.is_ident(level)
        && list.parse_args_with(punctuated::Punctuated::<Meta, Token![,]>::parse_terminated)
            .is_ok_and(|items| items.iter().any(|item| item.path().is_ident("unsafe_code"))))
}
fn override_lint(a: &Meta) -> bool {
    lint(a, "allow")
        || lint(a, "expect")
        || matches!(a,Meta::List(list) if list.path.is_ident("cfg_attr") &&
            list.parse_args_with(punctuated::Punctuated::<Meta,Token![,]>::parse_terminated)
            .is_ok_and(|items|items.iter().skip(1).any(override_lint)))
}
fn test_only(attrs: &[Attribute]) -> bool {
    attrs
        .iter()
        .any(|a| a.path().is_ident("cfg") && a.parse_args::<Ident>().is_ok_and(|i| i == "test"))
}

// Compare decimal digits exactly. Parsing to f64 would exempt underflow and
// values that round to one. syn represents a point-free 2f32 as LitInt.
fn threshold(expr: &Expr) -> Option<(Span, String)> {
    let Expr::Lit(literal) = expr else {
        return match expr {
            Expr::Paren(p) => threshold(&p.expr),
            Expr::Group(g) => threshold(&g.expr),
            Expr::Unary(u) => threshold(&u.expr),
            Expr::Binary(b) => threshold(&b.left).or_else(|| threshold(&b.right)),
            Expr::Cast(c) => threshold(&c.expr),
            Expr::Reference(r) => threshold(&r.expr),
            Expr::Field(f) => threshold(&f.base),
            Expr::Index(i) => threshold(&i.expr).or_else(|| threshold(&i.index)),
            Expr::Call(c) => c.args.iter().find_map(threshold),
            Expr::MethodCall(c) => {
                threshold(&c.receiver).or_else(|| c.args.iter().find_map(threshold))
            }
            _ => None,
        };
    };
    let (digits, text) = match &literal.lit {
        Lit::Float(f) => (f.base10_digits(), f.to_string()),
        Lit::Int(i) if matches!(i.suffix(), "f32" | "f64") => (i.base10_digits(), i.to_string()),
        _ => return None,
    };
    let (mantissa, exponent) = digits.split_once(['e', 'E']).unwrap_or((digits, "0"));
    let (whole, fraction) = mantissa.split_once('.').unwrap_or((mantissa, ""));
    let digits = format!("{whole}{fraction}");
    let nonzero = digits.trim_start_matches('0');
    let unit_power = fraction.len() as i64 - nonzero.len() as i64 + 1;
    let one = nonzero.trim_end_matches('0') == "1" && exponent.parse() == Ok(unit_power);
    (!nonzero.is_empty() && !one).then_some((literal.span(), text))
}

fn retired(name: &str, tokens: &[String]) -> bool {
    let mut words = Vec::new();
    let mut start = 0;
    let mut prev = '_';
    for (i, c) in name.char_indices() {
        let next = name[i + c.len_utf8()..].chars().next();
        if c == '_'
            || (c.is_uppercase() && (prev.is_lowercase() || next.is_some_and(char::is_lowercase)))
            || c.is_ascii_digit() != prev.is_ascii_digit()
        {
            if start < i {
                words.push(name[start..i].to_ascii_lowercase());
            }
            start = i + usize::from(c == '_');
        }
        prev = c;
    }
    if start < name.len() {
        words.push(name[start..].to_ascii_lowercase());
    }
    words.iter().enumerate().any(|(i, w)| {
        tokens.contains(w)
            || (w == "step"
                && tokens.iter().any(|t| t == "step numbering")
                && words
                    .get(i + 1)
                    .is_some_and(|n| n.starts_with(|c: char| c.is_ascii_digit())))
    })
}

#[derive(Default)]
struct Imports(Vec<(Vec<String>, Option<String>, Span)>);

impl Visit<'_> for Imports {
    fn visit_item(&mut self, item: &Item) {
        if !test_item(item) {
            visit::visit_item(self, item);
        }
    }
    fn visit_item_use(&mut self, u: &ItemUse) {
        self.import(&u.tree, &mut Vec::new());
    }
}
fn eq_path(parts: &[String], names: &[String], aliases: &[String]) -> bool {
    match parts.first().map(String::as_str) {
        Some("crate" | "self" | "super") => parts.iter().any(|p| aliases.contains(p)),
        Some(_) => names.contains(&parts[0]) || aliases.contains(&parts[0]),
        None => false,
    }
}
impl Imports {
    fn resolve(&self, aliases: &mut Vec<String>, eq_names: &[String]) {
        loop {
            let count = aliases.len();
            for (path, alias, _) in &self.0 {
                if let Some(alias) = alias
                    && eq_path(path, eq_names, aliases)
                    && !aliases.contains(alias)
                {
                    aliases.push(alias.clone());
                }
            }
            if count == aliases.len() {
                break;
            }
        }
    }

    fn import(&mut self, tree: &UseTree, parts: &mut Vec<String>) {
        match tree {
            UseTree::Path(p) => {
                parts.push(p.ident.unraw().to_string());
                self.import(&p.tree, parts);
                parts.pop();
            }
            UseTree::Group(g) => {
                for child in &g.items {
                    self.import(child, parts);
                }
            }
            leaf => {
                parts.push(match leaf {
                    UseTree::Name(n) => n.ident.unraw().to_string(),
                    UseTree::Rename(r) => r.ident.unraw().to_string(),
                    _ => "*".into(),
                });
                let alias = match leaf {
                    UseTree::Rename(r) => Some(r.rename.unraw().to_string()),
                    UseTree::Name(n) if n.ident == "self" => parts.iter().rev().nth(1).cloned(),
                    UseTree::Name(_) => parts.last().cloned(),
                    _ => None,
                };
                self.0.push((parts.clone(), alias, leaf.span()));
                parts.pop();
            }
        }
    }
}

struct Checker<'a> {
    policy: &'a Policy,
    eq_names: &'a [String],
    aliases: &'a [String],
    file: &'a Path,
    errors: &'a mut Vec<String>,
    forbid: bool,
    lower: bool,
    props: bool,
    fit: bool,
    production: bool,
    thresholds: bool,
}

impl Checker<'_> {
    fn report(&mut self, span: Span, rule: &str, message: &str) {
        self.errors.push(format!(
            "{}:{}: {rule}: {message}",
            self.file.display(),
            span.start().line
        ));
    }
    fn name(&mut self, id: &Ident) {
        if self.production && retired(&id.unraw().to_string(), &self.policy.retired) {
            self.report(id.span(), "retired-name", &id.to_string());
        }
    }
    fn path(&mut self, parts: &[String], span: Span) {
        if self.props && parts.iter().any(|s| s == "surface") {
            self.report(span, "surface", &parts.join("::"));
        }
        let direct = parts.first().is_some_and(|s| self.eq_names.contains(s));
        let forbidden = parts
            .iter()
            .any(|s| self.policy.fit_eq_forbidden.contains(s));
        let glob =
            parts.last().is_some_and(|s| s == "*") && eq_path(parts, self.eq_names, self.aliases);
        if self.fit
            && (forbidden
                || glob
                || (direct
                    && !parts
                        .get(1)
                        .is_some_and(|s| self.policy.fit_eq_allowlist.contains(s))))
        {
            self.report(span, "fit-eq", &parts.join("::"));
        }
    }
    fn check_unsafe(&mut self, token: Option<Token![unsafe]>) {
        if self.forbid
            && let Some(t) = token
        {
            self.report(t.span, "unsafe", "unsafe syntax");
        }
    }
}

macro_rules! declarations {
    ($($method:ident: $ty:ident),*) => {
        $(
            fn $method(&mut self, item: &'ast $ty) {
                self.name(&item.ident);
                visit::$method(self, item);
            }
        )*
    }
}

impl<'ast> Visit<'ast> for Checker<'_> {
    declarations!(
        visit_type_param:TypeParam,
        visit_const_param:ConstParam,
        visit_item_struct:ItemStruct,
        visit_item_enum:ItemEnum,
        visit_variant:Variant,
        visit_item_type:ItemType,
        visit_item_const:ItemConst,
        visit_item_static:ItemStatic,
        visit_pat_ident:PatIdent,
        visit_item_union:ItemUnion,
        visit_trait_item_type:TraitItemType,
        visit_trait_item_const:TraitItemConst,
        visit_impl_item_type:ImplItemType,
        visit_impl_item_const:ImplItemConst);
    fn visit_field(&mut self, f: &'ast Field) {
        if let Some(id) = &f.ident {
            self.name(id);
        }
        visit::visit_field(self, f);
    }
    fn visit_item(&mut self, item: &'ast Item) {
        if test_item(item) {
            return;
        }
        match item {
            Item::Mod(m) => {
                self.name(&m.ident);
                // The crate root declares the policy-owned surface module.
                let owner = self.file.ends_with("src/lib.rs")
                    && m.content.is_none()
                    && matches!(m.vis, Visibility::Public(_))
                    && self.file.with_file_name("surface/mod.rs").is_file();
                if self.props && m.ident == "surface" && !owner {
                    self.report(m.span(), "surface", "mod surface");
                }
                self.check_unsafe(m.unsafety);
            }
            Item::Trait(t) => {
                self.name(&t.ident);
                self.check_unsafe(t.unsafety);
            }
            Item::Impl(i) => self.check_unsafe(i.unsafety),
            Item::ExternCrate(e) => self.path(&[e.ident.unraw().to_string()], e.span()),
            Item::ForeignMod(m) if self.lower => self.report(m.span(), "foreign", "foreign block"),
            _ => (),
        }
        visit::visit_item(self, item);
    }
    fn visit_use_rename(&mut self, r: &'ast UseRename) {
        self.name(&r.rename);
        visit::visit_use_rename(self, r);
    }
    fn visit_item_macro(&mut self, m: &'ast ItemMacro) {
        if let Some(id) = &m.ident {
            self.name(id);
        }
        visit::visit_item_macro(self, m);
    }
    fn visit_expr_path(&mut self, e: &'ast ExprPath) {
        if self.props && e.path.is_ident("surface") {
            return;
        }
        visit::visit_expr_path(self, e);
    }
    fn visit_impl_item_fn(&mut self, f: &'ast ImplItemFn) {
        let production = self.production;
        self.production &= !test_only(&f.attrs);
        visit::visit_impl_item_fn(self, f);
        self.production = production;
    }
    fn visit_trait_item_fn(&mut self, f: &'ast TraitItemFn) {
        let production = self.production;
        self.production &= !test_only(&f.attrs);
        visit::visit_trait_item_fn(self, f);
        self.production = production;
    }
    fn visit_signature(&mut self, s: &'ast Signature) {
        self.name(&s.ident);
        self.check_unsafe(s.unsafety);
        visit::visit_signature(self, s);
    }
    fn visit_expr_unsafe(&mut self, e: &'ast ExprUnsafe) {
        self.check_unsafe(Some(e.unsafe_token));
        visit::visit_expr_unsafe(self, e);
    }
    fn visit_abi(&mut self, abi: &'ast Abi) {
        if self.forbid && abi.name.as_ref().is_none_or(|s| s.value().starts_with('C')) {
            self.report(abi.span(), "unsafe", "foreign ABI");
        }
    }
    fn visit_attribute(&mut self, a: &'ast Attribute) {
        if self.forbid && override_lint(&a.meta) {
            self.report(a.span(), "unsafe", "unsafe lint override");
        }
        if self.lower
            && (a.path().is_ident("no_mangle")
                || (a.path().is_ident("unsafe")
                    && a.parse_args::<Ident>().is_ok_and(|i| i == "no_mangle")))
        {
            self.report(a.span(), "foreign", "no_mangle");
        }
    }
    fn visit_path(&mut self, p: &'ast syn::Path) {
        if self.props || self.fit {
            self.path(
                &p.segments
                    .iter()
                    .map(|s| s.ident.unraw().to_string())
                    .collect::<Vec<_>>(),
                p.span(),
            );
        }
        visit::visit_path(self, p);
    }
    fn visit_expr_binary(&mut self, e: &'ast ExprBinary) {
        if self.production
            && self.thresholds
            && matches!(
                e.op,
                BinOp::Lt(_)
                    | BinOp::Le(_)
                    | BinOp::Gt(_)
                    | BinOp::Ge(_)
                    | BinOp::Eq(_)
                    | BinOp::Ne(_)
            )
        {
            for operand in [&e.left, &e.right] {
                if let Some((span, text)) = threshold(operand) {
                    self.report(span, "threshold", &text);
                }
            }
        }
        visit::visit_expr_binary(self, e);
    }
}
