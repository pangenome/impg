use std::fs;
use std::path::{Path, PathBuf};

fn main() {
    // Compile syng C library
    compile_syng();

    let out_dir = std::env::var("OUT_DIR").expect("OUT_DIR not set");

    // OUT_DIR is below <profile>/build in every cargo layout
    let build_dir = PathBuf::from(&out_dir)
        .ancestors()
        .find(|p| p.file_name().is_some_and(|n| n == "build"))
        .unwrap_or_else(|| panic!("no build directory above OUT_DIR {out_dir}"))
        .to_path_buf();
    let profile_dir = build_dir
        .parent()
        .unwrap_or_else(|| panic!("no profile directory above {}", build_dir.display()))
        .to_path_buf();

    // Copy wfmash binary (required at runtime)
    let wfmash_dir = dep_bindir("WFMASH");
    copy_dep_binary(&wfmash_dir, "wfmash", &profile_dir, true);

    // Copy wfmash's WFA2 shared libraries (needed at runtime)
    collect_shared_libs(&wfmash_dir, &profile_dir);

    // Copy FastGA binaries
    let fastga_binaries = [
        "FastGA", "FAtoGDB", "GIXmake", "GIXrm", "ALNtoPAF", "PAFtoALN", "ONEview",
    ];
    let fastga_dir = dep_bindir("FASTGA");
    for name in &fastga_binaries {
        copy_dep_binary(&fastga_dir, name, &profile_dir, false);
    }
}

/// Binary directory a `links` dependency exported. cargo sets
/// `DEP_<LINKS>_BINDIR` after that dependency's build script ran.
fn dep_bindir(links: &str) -> PathBuf {
    let var = format!("DEP_{links}_BINDIR");
    PathBuf::from(std::env::var(&var).unwrap_or_else(|_| panic!("{var} is not set")))
}

/// Copy `<binary_name>` from `src_dir` to `dest_dir`. Also copies to `$CARGO_HOME/bin/` if it exists (handles
/// `cargo install`). A missing binary fails the build if `required`, else it
/// is reported as a cargo warning.
fn copy_dep_binary(src_dir: &Path, binary_name: &str, dest_dir: &Path, required: bool) {
    let src = src_dir.join(binary_name);
    if !src.is_file() {
        let msg = format!("{binary_name} not found in {}", src_dir.display());
        if required {
            panic!("{msg}");
        }
        println!("cargo:warning={msg}");
        return;
    }

    // Copy to profile dir (e.g. target/release/). Always overwrite: a stale
    // copy from an older dependency revision must not survive a version bump.
    let dest = dest_dir.join(binary_name);
    if let Err(e) = fs::copy(&src, &dest) {
        println!(
            "cargo:warning=Failed to copy {binary_name} to {}: {e}",
            dest.display()
        );
    } else {
        set_executable(&dest);
    }

    // cargo sets OUT_DIR when it runs tests, and fastga-rs looks there. Test
    // executables are not siblings of the copy above, so they need this one.
    let out_dest = PathBuf::from(std::env::var("OUT_DIR").expect("OUT_DIR not set")).join(binary_name);
    if let Err(e) = fs::copy(&src, &out_dest) {
        println!(
            "cargo:warning=Failed to copy {binary_name} to {}: {e}",
            out_dest.display()
        );
    } else {
        set_executable(&out_dest);
    }

    // Copy to CARGO_HOME/bin/ if it exists (for `cargo install`)
    if let Ok(cargo_home) = std::env::var("CARGO_HOME") {
        let cargo_bin = PathBuf::from(cargo_home).join("bin");
        if cargo_bin.is_dir() {
            let cargo_dest = cargo_bin.join(binary_name);
            if let Err(e) = fs::copy(&src, &cargo_dest) {
                println!(
                    "cargo:warning=Failed to copy {binary_name} to {}: {e}",
                    cargo_dest.display()
                );
            } else {
                set_executable(&cargo_dest);
            }
        }
    }
}

/// Recursively find and copy shared libraries from `dir` to `dest_dir`.
fn collect_shared_libs(dir: &Path, dest_dir: &Path) {
    let entries = match fs::read_dir(dir) {
        Ok(e) => e,
        Err(_) => return,
    };

    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            collect_shared_libs(&path, dest_dir);
            continue;
        }

        let fname = entry.file_name();
        let fname_str = fname.to_string_lossy();

        // Match *.so* or *.dylib
        let is_shared_lib = fname_str.contains(".so") || fname_str.ends_with(".dylib");
        if !is_shared_lib || !path.is_file() {
            continue;
        }

        // Copy to profile dir, overwriting any stale copy
        let dest = dest_dir.join(&fname);
        if let Err(e) = fs::copy(&path, &dest) {
            println!(
                "cargo:warning=Failed to copy {} to {}: {e}",
                fname_str,
                dest.display()
            );
        }

        // Copy to CARGO_HOME/lib/ if it exists
        if let Ok(cargo_home) = std::env::var("CARGO_HOME") {
            let cargo_lib = PathBuf::from(cargo_home).join("lib");
            let _ = fs::create_dir_all(&cargo_lib);
            let cargo_dest = cargo_lib.join(&fname);
            if let Err(e) = fs::copy(&path, &cargo_dest) {
                println!(
                    "cargo:warning=Failed to copy {} to {}: {e}",
                    fname_str,
                    cargo_dest.display()
                );
            }
        }
    }
}

#[cfg(unix)]
fn set_executable(path: &Path) {
    use std::os::unix::fs::PermissionsExt;
    if let Ok(metadata) = fs::metadata(path) {
        let mut perms = metadata.permissions();
        perms.set_mode(perms.mode() | 0o111);
        let _ = fs::set_permissions(path, perms);
    }
}

#[cfg(not(unix))]
fn set_executable(_path: &Path) {}

/// Compile syng C files into libsyng.a and link it. ONElib.c is not among
/// them: the onecode crate compiles the one ONElib that impg, fastga-rs and
/// sweepga link, with the patches syng's copy carries.
fn compile_syng() {
    let syng_dir = PathBuf::from("vendor/syng");

    let c_files = [
        "syngbwt3.c",
        "rskip.c",
        "kmerhash.c",
        "seqhash.c",
        "syncmerset.c",
        "seqio.c",
        "utils.c",
        "array.c",
        "hash.c",
        "dict.c",
        "impg_syng_helpers.c",
    ];

    let mut build = cc::Build::new();
    build
        .include(&syng_dir)
        .opt_level(3)
        .define("ONEIO", None)
        // syng was written where char is signed. It is unsigned on aarch64, and
        // there syngBWTadvanceRank walked to a negative node and aborted.
        .flag_if_supported("-fsigned-char")
        .warnings(false);

    for file in &c_files {
        build.file(syng_dir.join(file));
    }

    build.compile("syng");

    // Link zlib (required by seqio.c)
    println!("cargo:rustc-link-lib=z");
    // Rerun if any syng source changes
    println!("cargo:rerun-if-changed=vendor/syng");
}
