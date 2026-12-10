//! macOS: like other Mac programs, Formula keeps running when its last window is closed (the
//! menu bar and Dock icon stay). A command from the menu bar then opens a window to carry it
//! out (File ▸ New, File ▸ Open…).
//!
//! macOS tells a program its Dock icon was clicked with a "reopen" Apple event. Formula then
//! brings back a minimised window, if every window is minimised, and otherwise does nothing:
//! a click on the Dock icon doesn't start a new document.

use std::path::PathBuf;
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Mutex, OnceLock};

static REOPEN: AtomicBool = AtomicBool::new(false);
static CTX: OnceLock<egui::Context> = OnceLock::new();
/// Files macOS asked Formula to open (Finder's Open With, a double-click, a file dropped on
/// the Dock icon), not yet opened.
static OPENED: Mutex<Vec<PathBuf>> = Mutex::new(Vec::new());

/// Files macOS asked Formula to open since the last call.
pub fn take_opened() -> Vec<PathBuf> {
    std::mem::take(&mut *OPENED.lock().unwrap())
}

/// Get ready for the "open documents" Apple event before the program starts (macOS; nothing
/// elsewhere). Called before the event loop runs, so a file that starts Formula is caught too.
pub fn before_launch() {
    #[cfg(target_os = "macos")]
    imp::before_launch();
}

/// A menu-bar command was chosen with every window closed, since the last call: a window
/// with a new document is needed to carry it out.
pub fn take_reopen() -> bool {
    REOPEN.swap(false, Ordering::SeqCst)
}

/// Listen for Dock-icon clicks and add the Window menu (macOS; nothing elsewhere).
pub fn install(ctx: &egui::Context) {
    let _ = CTX.set(ctx.clone());
    #[cfg(target_os = "macos")]
    {
        imp::install();
        imp::window_menu();
    }
}

/// What was chosen in the Mac menu bar.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Fired {
    /// The item at this place in the menus last given to `set_menus`.
    Item(usize),
    Quit,
    About,
}

/// The menu bar item chosen since the last call, if any.
pub fn take_menu_action() -> Option<Fired> {
    #[cfg(target_os = "macos")]
    return imp::take_fired();
    #[cfg(not(target_os = "macos"))]
    None
}

/// Quit was chosen in the menu bar (taken only if so).
pub fn quit_chosen() -> bool {
    #[cfg(target_os = "macos")]
    return imp::take_quit();
    #[cfg(not(target_os = "macos"))]
    false
}

/// Show these menus in the Mac menu bar (after the program's own menu). Called every frame
/// for the front window; only what changed is passed on to the menu bar.
#[allow(unused_variables)]
pub fn set_menus(spec: &[crate::app::MenuSpec]) {
    #[cfg(target_os = "macos")]
    imp::set_menus(spec);
}

/// Keep the Window menu and the Dock icon's menu listing exactly the windows that are open
/// (a hidden window is left out). Called every frame; cheap.
pub fn tidy_window_list() {
    #[cfg(target_os = "macos")]
    imp::tidy();
}

#[cfg(target_os = "macos")]
mod imp {
    use objc2::rc::Retained;
    use objc2::runtime::{AnyObject, NSObject, NSObjectProtocol};
    use objc2::{AllocAnyThread, class, define_class, msg_send, sel};

    define_class!(
        // SAFETY: NSObject has no subclassing requirements, and the class has no Drop.
        #[unsafe(super(NSObject))]
        #[name = "FormulaReopenHandler"]
        struct ReopenHandler;

        unsafe impl NSObjectProtocol for ReopenHandler {}

        impl ReopenHandler {
            /// The "reopen application" Apple event (a click on the Dock icon).
            /// AppKit is about to finish starting: from now on Formula opens the files macOS
            /// passes it (AppKit's own handler, replaced here, would refuse them).
            #[unsafe(method(willFinishLaunching:))]
            fn will_finish_launching(&self, _note: *mut AnyObject) {
                // SAFETY: called once on the main thread by the notification centre.
                unsafe { handle(self, b"aevt", b"odoc", sel!(handleOpen:withReply:)) };
            }

            /// The "open documents" Apple event: a list of files.
            #[unsafe(method(handleOpen:withReply:))]
            fn handle_open(&self, event: *mut AnyObject, _reply: *mut AnyObject) {
                // SAFETY: Apple event descriptors, read on the main thread.
                let files = unsafe { event_files(event) };
                super::OPENED.lock().unwrap().extend(files);
                unsafe { show_a_window() };
                if let Some(c) = super::CTX.get() {
                    c.request_repaint();
                }
            }

            #[unsafe(method(handleReopen:withReply:))]
            fn handle_reopen(&self, _event: *mut AnyObject, _reply: *mut AnyObject) {
                // SAFETY: Apple events are delivered on the main thread; these are plain
                // AppKit messages on NSApplication and its windows.
                unsafe { restore_minimised() };
                if let Some(c) = super::CTX.get() {
                    c.request_repaint();
                }
            }
        }
    );

    /// Have Apple events of this class and kind sent to the handler.
    unsafe fn handle(h: &ReopenHandler, class: &[u8; 4], id: &[u8; 4], sel: objc2::runtime::Sel) {
        unsafe {
            let mgr: *mut AnyObject = msg_send![class!(NSAppleEventManager), sharedAppleEventManager];
            if !mgr.is_null() {
                let h: &AnyObject = h;
                let _: () = msg_send![mgr, setEventHandler: h, andSelector: sel, forEventClass: u32::from_be_bytes(*class), andEventID: u32::from_be_bytes(*id)];
            }
        }
    }

    /// The files of an "open documents" event (its direct object: a list of file URLs).
    unsafe fn event_files(event: *mut AnyObject) -> Vec<std::path::PathBuf> {
        let mut out = Vec::new();
        if event.is_null() {
            return out;
        }
        unsafe {
            let list: *mut AnyObject = msg_send![event, paramDescriptorForKeyword: u32::from_be_bytes(*b"----")];
            if list.is_null() {
                return out;
            }
            let n: isize = msg_send![list, numberOfItems];
            // One file sent on its own is not a list.
            let items: Vec<*mut AnyObject> = if n == 0 { vec![list] } else { (1..=n).map(|i| msg_send![list, descriptorAtIndex: i]).collect() };
            for d in items {
                if d.is_null() {
                    continue;
                }
                let url: *mut AnyObject = msg_send![d, fileURLValue];
                if url.is_null() {
                    continue;
                }
                let path: *mut AnyObject = msg_send![url, path];
                if path.is_null() {
                    continue;
                }
                let c: *const std::ffi::c_char = msg_send![path, UTF8String];
                if !c.is_null() {
                    out.push(std::path::PathBuf::from(std::ffi::CStr::from_ptr(c).to_string_lossy().into_owned()));
                }
            }
        }
        out
    }

    fn handler() -> &'static ReopenHandler {
        static H: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
        let p = *H.get_or_init(|| {
            let this = ReopenHandler::alloc().set_ivars(());
            // SAFETY: NSObject's init on a freshly allocated object; never released.
            let h: Retained<ReopenHandler> = unsafe { msg_send![super(this), init] };
            Retained::into_raw(h) as usize
        });
        // SAFETY: the object is kept alive for the rest of the program (see above).
        unsafe { &*(p as *const ReopenHandler) }
    }

    /// Watch for AppKit finishing its start, to take over "open documents" then.
    pub fn before_launch() {
        let h = handler();
        unsafe {
            let centre: *mut AnyObject = msg_send![class!(NSNotificationCenter), defaultCenter];
            let name = objc2_foundation::NSString::from_str("NSApplicationWillFinishLaunchingNotification");
            let none: *mut AnyObject = std::ptr::null_mut();
            let obs: &AnyObject = h;
            let _: () = msg_send![centre, addObserver: obs, selector: sel!(willFinishLaunching:), name: &*name, object: none];
        }
    }

    /// With no window on screen, bring back the program's (hidden) main window, so the
    /// program draws again and can put a new document in it.
    unsafe fn show_a_window() {
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return;
            }
            let windows: *mut AnyObject = msg_send![app, windows];
            if windows.is_null() {
                return;
            }
            let n: usize = msg_send![windows, count];
            let mut first: *mut AnyObject = std::ptr::null_mut();
            for i in 0..n {
                let w: *mut AnyObject = msg_send![windows, objectAtIndex: i];
                if w.is_null() {
                    continue;
                }
                let visible: bool = msg_send![w, isVisible];
                if visible {
                    // A window is already on screen: nothing to bring back.
                    return;
                }
                let can_main: bool = msg_send![w, canBecomeMainWindow];
                if first.is_null() && can_main {
                    first = w;
                }
            }
            if first.is_null() && n > 0 {
                first = msg_send![windows, objectAtIndex: 0usize];
            }
            if !first.is_null() {
                let none: *mut AnyObject = std::ptr::null_mut();
                let _: () = msg_send![first, makeKeyAndOrderFront: none];
            }
        }
    }

    /// A click on the Dock icon: when no window is on screen but some are minimised, the first
    /// of them comes back (what AppKit does for other programs). Hidden windows (every
    /// document closed) stay hidden.
    unsafe fn restore_minimised() {
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return;
            }
            let windows: *mut AnyObject = msg_send![app, windows];
            if windows.is_null() {
                return;
            }
            let n: usize = msg_send![windows, count];
            let mut mini: *mut AnyObject = std::ptr::null_mut();
            for i in 0..n {
                let w: *mut AnyObject = msg_send![windows, objectAtIndex: i];
                if w.is_null() {
                    continue;
                }
                let visible: bool = msg_send![w, isVisible];
                if visible {
                    return;
                }
                let minimised: bool = msg_send![w, isMiniaturized];
                if mini.is_null() && minimised {
                    mini = w;
                }
            }
            if !mini.is_null() {
                let none: *mut AnyObject = std::ptr::null_mut();
                let _: () = msg_send![mini, deminiaturize: none];
            }
        }
    }

    /// The standard Window menu. macOS lists a program's windows (by their titles) in it and
    /// in the menu of its Dock icon; without one the Dock menu shows no windows.
    pub fn window_menu() {
        use objc2::runtime::Sel;
        use objc2_foundation::NSString;
        // SAFETY: plain AppKit messages, on the main thread (called from the program's start).
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return;
            }
            let mut bar: *mut AnyObject = msg_send![app, mainMenu];
            if bar.is_null() {
                let m: *mut AnyObject = msg_send![class!(NSMenu), alloc];
                bar = msg_send![m, initWithTitle: &*NSString::from_str("")];
                let _: () = msg_send![app, setMainMenu: bar];
            }
            let title = NSString::from_str("Window");
            let m: *mut AnyObject = msg_send![class!(NSMenu), alloc];
            let menu: *mut AnyObject = msg_send![m, initWithTitle: &*title];
            let add = |name: &str, action: Sel, key: &str| {
                let _: *mut AnyObject = msg_send![menu, addItemWithTitle: &*NSString::from_str(name), action: action, keyEquivalent: &*NSString::from_str(key)];
            };
            add("Minimize", sel!(performMiniaturize:), "m");
            add("Zoom", sel!(performZoom:), "");
            let sep: *mut AnyObject = msg_send![class!(NSMenuItem), separatorItem];
            let _: () = msg_send![menu, addItem: sep];
            add("Bring All to Front", sel!(arrangeInFront:), "");
            let none: Option<Sel> = None;
            let holder: *mut AnyObject = msg_send![bar, addItemWithTitle: &*title, action: none, keyEquivalent: &*NSString::from_str("")];
            let _: () = msg_send![bar, setSubmenu: menu, forItem: holder];
            // AppKit fills it with the open windows from now on.
            let _: () = msg_send![app, setWindowsMenu: menu];
        }
    }

    /// Hidden windows (the first window, kept while others are open) are left out of the
    /// window lists; shown or minimised ones are listed.
    pub fn tidy() {
        // SAFETY: plain AppKit messages on the program's windows, on the main thread.
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return;
            }
            let windows: *mut AnyObject = msg_send![app, windows];
            if windows.is_null() {
                return;
            }
            let n: usize = msg_send![windows, count];
            for i in 0..n {
                let w: *mut AnyObject = msg_send![windows, objectAtIndex: i];
                if w.is_null() {
                    continue;
                }
                let titled: bool = msg_send![w, canBecomeMainWindow];
                if !titled {
                    continue;
                }
                let visible: bool = msg_send![w, isVisible];
                let mini: bool = msg_send![w, isMiniaturized];
                let leave_out = !(visible || mini);
                let now: bool = msg_send![w, isExcludedFromWindowsMenu];
                if now != leave_out {
                    let _: () = msg_send![w, setExcludedFromWindowsMenu: leave_out];
                }
            }
        }
    }

    // ---- The menu bar --------------------------------------------------------------------

    use super::Fired;
    use crate::app::{MenuKind, MenuSpec};
    use objc2_foundation::NSString;
    use std::cell::RefCell;
    use std::sync::Mutex;

    /// Chosen item and the menu-bar version it belongs to.
    static FIRED: Mutex<Option<(u64, Fired)>> = Mutex::new(None);
    static VERSION: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
    const TAG_QUIT: isize = -1;
    const TAG_ABOUT: isize = -2;

    define_class!(
        // SAFETY: NSObject has no subclassing requirements, and the class has no Drop.
        #[unsafe(super(NSObject))]
        #[name = "FormulaMenuTarget"]
        struct MenuTarget;

        unsafe impl NSObjectProtocol for MenuTarget {}

        impl MenuTarget {
            /// A menu bar item was chosen.
            #[unsafe(method(menuAction:))]
            fn menu_action(&self, sender: *mut AnyObject) {
                // SAFETY: plain AppKit messages, on the main thread (menu actions run there).
                unsafe { chosen(sender) };
            }
        }
    );

    /// A menu item's action: by mouse, note it for the front window; by its key, hand the key
    /// to the window as if there were no menu bar, so text being edited gets ⌘C, ⌘V… and
    /// the drawing its usual key handling.
    unsafe fn chosen(sender: *mut AnyObject) {
        let tag = tag_of(sender);
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if tag >= 0 && !app.is_null() {
                let ev: *mut AnyObject = msg_send![app, currentEvent];
                if !ev.is_null() {
                    let kind: usize = msg_send![ev, type];
                    // NSEventTypeKeyDown
                    if kind == 10 {
                        let win: *mut AnyObject = msg_send![app, keyWindow];
                        if !win.is_null() {
                            let r: *mut AnyObject = msg_send![win, firstResponder];
                            if !r.is_null() {
                                let _: () = msg_send![r, keyDown: ev];
                            }
                        }
                        return;
                    }
                }
            }
        }
        let fired = match tag {
            TAG_QUIT => Fired::Quit,
            TAG_ABOUT => Fired::About,
            t => Fired::Item(t as usize),
        };
        let v = VERSION.load(std::sync::atomic::Ordering::SeqCst);
        *FIRED.lock().unwrap() = Some((v, fired));
        // With every window closed nothing is drawn: bring a window back (as a click on the
        // Dock icon does) to carry out the command.
        // SAFETY: plain AppKit messages, on the main thread.
        // SAFETY: as above.
        if fired == Fired::Quit && unsafe { !any_window_visible() } {
            // Nothing open, nothing to save.
            crate::recover::goodbye();
            unsafe {
                let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
                let none: *mut AnyObject = std::ptr::null_mut();
                let _: () = msg_send![app, terminate: none];
            }
        }
        if fired != Fired::Quit && unsafe { !any_window_visible() } {
            super::REOPEN.store(true, std::sync::atomic::Ordering::SeqCst);
            unsafe { show_a_window() };
        }
        if let Some(c) = super::CTX.get() {
            c.request_repaint();
        }
    }

    unsafe fn any_window_visible() -> bool {
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return true;
            }
            let windows: *mut AnyObject = msg_send![app, windows];
            if windows.is_null() {
                return true;
            }
            let n: usize = msg_send![windows, count];
            (0..n).any(|i| {
                let w: *mut AnyObject = msg_send![windows, objectAtIndex: i];
                !w.is_null() && {
                    let v: bool = msg_send![w, isVisible];
                    v
                }
            })
        }
    }

    fn tag_of(item: *mut AnyObject) -> isize {
        // SAFETY: `item` is the NSMenuItem that sent the action.
        unsafe { msg_send![item, tag] }
    }

    pub fn take_quit() -> bool {
        let mut f = FIRED.lock().unwrap();
        if matches!(*f, Some((_, Fired::Quit))) {
            *f = None;
            true
        } else {
            false
        }
    }

    pub fn take_fired() -> Option<Fired> {
        let f = FIRED.lock().unwrap().take()?;
        match f {
            (_, Fired::Quit | Fired::About) => Some(f.1),
            (v, item) if v == VERSION.load(std::sync::atomic::Ordering::SeqCst) => Some(item),
            _ => None,
        }
    }

    #[derive(Default)]
    struct Bar {
        target: Option<*mut AnyObject>,
        /// Our menus' items in the menu bar.
        top: Vec<*mut AnyObject>,
        /// The NSMenuItem of each written-down item (null for others).
        items: Vec<*mut AnyObject>,
        last: Vec<MenuSpec>,
    }

    thread_local! {
        static BAR: RefCell<Bar> = RefCell::new(Bar::default());
    }

    /// "⇧⌘S" → ("s", ⇧⌘). Keys without ⌘ are left to the window.
    fn key_equivalent(keys: &str) -> Option<(String, usize)> {
        const CMD: usize = 1 << 20;
        const SHIFT: usize = 1 << 17;
        const ALT: usize = 1 << 19;
        const CTRL: usize = 1 << 18;
        let mut mask = 0;
        let mut key = String::new();
        for ch in keys.chars() {
            match ch {
                '⌘' => mask |= CMD,
                '⇧' => mask |= SHIFT,
                '⌥' => mask |= ALT,
                '⌃' => mask |= CTRL,
                '−' => key.push('-'),
                c => key.extend(c.to_lowercase()),
            }
        }
        if mask & CMD == 0 || key.chars().count() != 1 {
            return None;
        }
        // A shifted character already says Shift.
        if !key.chars().next().unwrap().is_alphanumeric() && matches!(key.as_str(), ">" | "<" | "+" | "?" | ":" | "{" | "}") {
            mask &= !SHIFT;
        }
        Some((key, mask))
    }

    unsafe fn ns_menu(title: &str) -> *mut AnyObject {
        unsafe {
            let m: *mut AnyObject = msg_send![class!(NSMenu), alloc];
            let m: *mut AnyObject = msg_send![m, initWithTitle: &*NSString::from_str(title)];
            // Enabled or not as the menu code says, not by AppKit's guess.
            let _: () = msg_send![m, setAutoenablesItems: false];
            m
        }
    }

    unsafe fn ns_item(title: &str, target: *mut AnyObject, tag: isize) -> *mut AnyObject {
        unsafe {
            let it: *mut AnyObject = msg_send![class!(NSMenuItem), alloc];
            let it: *mut AnyObject = msg_send![it, initWithTitle: &*NSString::from_str(title), action: sel!(menuAction:), keyEquivalent: &*NSString::from_str("")];
            let _: () = msg_send![it, setTarget: target];
            let _: () = msg_send![it, setTag: tag];
            it
        }
    }

    /// A small colour sample for an item.
    unsafe fn swatch(c: [u8; 3]) -> *mut AnyObject {
        use objc2_foundation::{NSPoint, NSRect, NSSize};
        unsafe {
            let size = NSSize::new(22.0, 12.0);
            let img: *mut AnyObject = msg_send![class!(NSImage), alloc];
            let img: *mut AnyObject = msg_send![img, initWithSize: size];
            let _: () = msg_send![img, lockFocus];
            let col: *mut AnyObject = msg_send![class!(NSColor), colorWithSRGBRed: c[0] as f64 / 255.0, green: c[1] as f64 / 255.0, blue: c[2] as f64 / 255.0, alpha: 1.0f64];
            let _: () = msg_send![col, setFill];
            let _: () = msg_send![class!(NSBezierPath), fillRect: NSRect::new(NSPoint::new(0.0, 0.0), size)];
            let _: () = msg_send![img, unlockFocus];
            img
        }
    }

    /// Bring an item's enabled state, tick and tip up to date.
    unsafe fn update(it: *mut AnyObject, s: &MenuSpec, was: Option<&MenuSpec>) {
        unsafe {
            if was.is_none_or(|w| w.enabled != s.enabled) {
                let _: () = msg_send![it, setEnabled: s.enabled];
            }
            if was.is_none_or(|w| w.checked != s.checked) {
                let _: () = msg_send![it, setState: if s.checked == Some(true) { 1isize } else { 0 }];
            }
            if was.is_none_or(|w| w.tip != s.tip) {
                let tip = NSString::from_str(&s.tip);
                let tip: Option<&NSString> = if s.tip.is_empty() { None } else { Some(&tip) };
                let _: () = msg_send![it, setToolTip: tip];
            }
        }
    }

    /// The program menu's Quit and About go through the windows (Quit asks to save changes).
    unsafe fn hook_app_menu(bar: *mut AnyObject, target: *mut AnyObject) {
        unsafe {
            let n: isize = msg_send![bar, numberOfItems];
            if n == 0 {
                return;
            }
            let first: *mut AnyObject = msg_send![bar, itemAtIndex: 0isize];
            let menu: *mut AnyObject = msg_send![first, submenu];
            if menu.is_null() {
                return;
            }
            let k: isize = msg_send![menu, numberOfItems];
            for i in 0..k {
                let it: *mut AnyObject = msg_send![menu, itemAtIndex: i];
                // "About formula" (the program file's name) → "About Formula".
                let title: *mut NSString = msg_send![it, title];
                if let Some(t) = title.as_ref() {
                    let t = t.to_string();
                    if let Some(head) = t.strip_suffix(" formula") {
                        let _: () = msg_send![it, setTitle: &*NSString::from_str(&format!("{} Formula", head))];
                    }
                }
                let action: Option<objc2::runtime::Sel> = msg_send![it, action];
                let tag = match action {
                    Some(a) if a == sel!(terminate:) => TAG_QUIT,
                    Some(a) if a == sel!(orderFrontStandardAboutPanel:) => TAG_ABOUT,
                    _ => continue,
                };
                let _: () = msg_send![it, setTarget: target];
                let _: () = msg_send![it, setAction: sel!(menuAction:)];
                let _: () = msg_send![it, setTag: tag];
            }
        }
    }

    pub fn set_menus(spec: &[MenuSpec]) {
        BAR.with(|b| {
            let mut b = b.borrow_mut();
            // SAFETY: plain AppKit messages, on the main thread (called from drawing).
            unsafe {
                let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
                if app.is_null() {
                    return;
                }
                let bar: *mut AnyObject = msg_send![app, mainMenu];
                if bar.is_null() {
                    return;
                }
                let target = match b.target {
                    Some(t) => t,
                    None => {
                        let this = MenuTarget::alloc().set_ivars(());
                        let t: Retained<MenuTarget> = msg_send![super(this), init];
                        // Lives as long as the program.
                        let t = Retained::into_raw(t) as *mut AnyObject;
                        hook_app_menu(bar, t);
                        b.target = Some(t);
                        t
                    }
                };
                let same = b.last.len() == spec.len() && b.last.iter().zip(spec).all(|(a, s)| a.same_place(s));
                if same {
                    for (i, s) in spec.iter().enumerate() {
                        let it = b.items[i];
                        if !it.is_null() && b.last[i] != *s {
                            update(it, s, Some(&b.last[i]));
                        }
                    }
                    b.last = spec.to_vec();
                    return;
                }
                // Something was added, removed or renamed: write the menus anew.
                VERSION.fetch_add(1, std::sync::atomic::Ordering::SeqCst);
                for it in b.top.drain(..) {
                    let _: () = msg_send![bar, removeItem: it];
                }
                let mut items = vec![std::ptr::null_mut(); spec.len()];
                let mut stack: Vec<*mut AnyObject> = Vec::new();
                let mut top = Vec::new();
                for (i, s) in spec.iter().enumerate() {
                    let parent = stack.last().copied();
                    // The menu keeps the item; ours is let go.
                    let add = |it: *mut AnyObject, ours: bool| {
                        if let Some(p) = parent {
                            let _: () = msg_send![p, addItem: it];
                        }
                        if ours {
                            let _: () = msg_send![it, release];
                        }
                    };
                    match s.kind {
                        MenuKind::Sub => {
                            let it = ns_item(&s.label, target, -100);
                            let _: () = msg_send![it, setAction: Option::<objc2::runtime::Sel>::None];
                            let sub = ns_menu(&s.label);
                            let _: () = msg_send![it, setSubmenu: sub];
                            let _: () = msg_send![sub, release];
                            if parent.is_none() {
                                // After the program menu; Help last, after the Window menu.
                                if s.label == "Help" {
                                    let _: () = msg_send![bar, addItem: it];
                                    let _: () = msg_send![app, setHelpMenu: sub];
                                } else {
                                    let _: () = msg_send![bar, insertItem: it, atIndex: (1 + top.len()) as isize];
                                }
                                let _: () = msg_send![it, release];
                                top.push(it);
                            } else {
                                add(it, true);
                            }
                            stack.push(sub);
                        }
                        MenuKind::End => {
                            stack.pop();
                        }
                        MenuKind::Separator => {
                            let sep: *mut AnyObject = msg_send![class!(NSMenuItem), separatorItem];
                            add(sep, false);
                        }
                        MenuKind::Note => {
                            // Long notes over a few lines.
                            let mut line = String::new();
                            let mut lines = Vec::new();
                            for w in s.label.split(' ') {
                                if !line.is_empty() && line.chars().count() + w.chars().count() > 48 {
                                    lines.push(std::mem::take(&mut line));
                                }
                                if !line.is_empty() {
                                    line.push(' ');
                                }
                                line.push_str(w);
                            }
                            lines.push(line);
                            for l in lines {
                                let it = ns_item(&l, target, -100);
                                let _: () = msg_send![it, setEnabled: false];
                                add(it, true);
                            }
                        }
                        MenuKind::Item => {
                            let it = ns_item(&s.label, target, i as isize);
                            if let Some((key, mask)) = key_equivalent(&s.keys) {
                                let _: () = msg_send![it, setKeyEquivalent: &*NSString::from_str(&key)];
                                let _: () = msg_send![it, setKeyEquivalentModifierMask: mask];
                            }
                            if let Some(c) = s.swatch {
                                let img = swatch(c);
                                let _: () = msg_send![it, setImage: img];
                                let _: () = msg_send![img, release];
                            }
                            update(it, s, None);
                            add(it, true);
                            items[i] = it;
                        }
                    }
                }
                b.top = top;
                b.items = items;
                b.last = spec.to_vec();
            }
        });
    }

    pub fn install() {
        // 'aevt' / 'rapp': kCoreEventClass / kAEReopenApplication. SAFETY: the handler lives
        // for the rest of the program, and the selector matches the method above.
        unsafe { handle(handler(), b"aevt", b"rapp", sel!(handleReopen:withReply:)) };
    }
}
