//! macOS, App Store version: permission to open recent files again.
//!
//! In Apple's sandbox a program may open only the files the user picks, and only until it
//! quits. To open one again later (File ▸ Open Recent) it has to keep a "security-scoped
//! bookmark", made while it still has the permission. Formula keeps one for each recent file,
//! in recent-access.json next to recent.json. Outside the sandbox none of this is needed and
//! nothing is written.

use std::path::{Path, PathBuf};

/// The list of recent files changed: keep the permissions of the files on it, and store a
/// fresh one for `opened`, the file just opened or saved.
#[allow(unused_variables)]
pub fn remember(recent: &[PathBuf], opened: Option<&Path>) {
    #[cfg(target_os = "macos")]
    if imp::sandboxed() {
        imp::remember(recent, opened);
    }
}

/// Get back the permission to open a recent file. Returns where the file is now: a bookmark
/// follows a file that was renamed or moved.
pub fn regain(p: &Path) -> PathBuf {
    #[cfg(target_os = "macos")]
    if imp::sandboxed() {
        if let Some(q) = imp::regain(p) {
            return q;
        }
    }
    p.to_path_buf()
}

#[cfg(target_os = "macos")]
pub(crate) mod imp {
    use objc2::rc::Retained;
    use objc2::runtime::Bool;
    use objc2_foundation::{NSData, NSString, NSURL, NSURLBookmarkCreationOptions, NSURLBookmarkResolutionOptions};
    use std::collections::{BTreeMap, BTreeSet};
    use std::path::{Path, PathBuf};
    use std::sync::Mutex;

    /// Files whose permission was regained since Formula started. It is kept until Formula
    /// quits, so the drawing can be saved as well.
    static HELD: Mutex<BTreeSet<PathBuf>> = Mutex::new(BTreeSet::new());

    /// Is Formula running in the sandbox? macOS sets this variable for programs that are.
    pub fn sandboxed() -> bool {
        std::env::var_os("APP_SANDBOX_CONTAINER_ID").is_some()
    }

    type Bookmarks = BTreeMap<PathBuf, Vec<u8>>;

    fn file() -> Option<PathBuf> {
        Some(crate::recover::data_dir()?.join("recent-access.json"))
    }

    fn load() -> Bookmarks {
        file().and_then(|f| std::fs::read(f).ok()).and_then(|t| serde_json::from_slice(&t).ok()).unwrap_or_default()
    }

    pub fn remember(recent: &[PathBuf], opened: Option<&Path>) {
        let mut all = load();
        all.retain(|p, _| recent.contains(p));
        if let Some(p) = opened {
            if let Some(b) = bookmark(p) {
                all.insert(p.to_path_buf(), b);
            }
        }
        if let Some(f) = file() {
            if let Some(d) = f.parent() {
                let _ = std::fs::create_dir_all(d);
            }
            let _ = std::fs::write(f, serde_json::to_vec(&all).unwrap_or_default());
        }
    }

    pub fn regain(p: &Path) -> Option<PathBuf> {
        let url = resolve(load().get(p)?)?;
        let path = PathBuf::from(url.path()?.to_string());
        let mut held = HELD.lock().unwrap();
        if !held.contains(&path) {
            // SAFETY: a file URL made from a bookmark; the permission is deliberately never
            // given back (see HELD).
            if unsafe { url.startAccessingSecurityScopedResource() } {
                held.insert(path.clone());
            }
        }
        Some(path.canonicalize().unwrap_or(path))
    }

    pub fn bookmark(p: &Path) -> Option<Vec<u8>> {
        let url = NSURL::fileURLWithPath(&NSString::from_str(p.to_str()?));
        let data = url
            .bookmarkDataWithOptions_includingResourceValuesForKeys_relativeToURL_error(NSURLBookmarkCreationOptions::WithSecurityScope, None, None)
            .ok()?;
        Some(data.to_vec())
    }

    pub fn resolve(bookmark: &[u8]) -> Option<Retained<NSURL>> {
        let mut stale = Bool::NO;
        // SAFETY: `stale` outlives the call.
        unsafe {
            NSURL::URLByResolvingBookmarkData_options_relativeToURL_bookmarkDataIsStale_error(
                &NSData::with_bytes(bookmark),
                NSURLBookmarkResolutionOptions::WithSecurityScope,
                None,
                &mut stale,
            )
        }
        .ok()
    }
}
