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
    Settings,
}

/// The menu bar item chosen since the last call, if any.
pub fn take_menu_action() -> Option<Fired> {
    #[cfg(target_os = "macos")]
    return imp::take_fired();
    #[cfg(not(target_os = "macos"))]
    None
}

/// The accent colour chosen in System Settings (macOS; none elsewhere).
pub fn accent_color() -> Option<[u8; 3]> {
    #[cfg(target_os = "macos")]
    return imp::accent_color();
    #[cfg(not(target_os = "macos"))]
    None
}

/// Formula's own light or dark look, for the parts macOS draws (title bars, alerts, file
/// windows); none follows the system.
#[allow(unused_variables)]
pub fn set_appearance(choice: Option<&str>) {
    #[cfg(target_os = "macos")]
    imp::set_appearance(choice);
}

/// A button of an alert.
#[derive(Clone, Copy, PartialEq)]
pub enum AlertButton {
    /// The first button: Return presses it.
    Default,
    /// Escape presses it.
    Cancel,
    /// Throws something away: ⌘D presses it, as "Don't Save" in other programs.
    Destroy,
}

/// Show the Mac's alert and wait for the answer: the place of the button pressed. None where
/// there is no such alert (Windows, Linux); the caller then asks in its own window.
#[allow(unused_variables)]
pub fn alert(title: &str, text: &str, warning: bool, buttons: &[(&str, AlertButton)]) -> Option<usize> {
    #[cfg(target_os = "macos")]
    return imp::alert(title, text, warning, buttons);
    #[cfg(not(target_os = "macos"))]
    None
}

/// Print a PDF with the Mac's print window. True when it was sent to the printer, false when
/// the user cancelled.
#[cfg(target_os = "macos")]
pub fn print_pdf(pdf: &[u8], job: &str) -> Result<bool, String> {
    imp::print_pdf(pdf, job)
}

/// Show in the title bar whether the document has unsaved changes (the dot in the close
/// button) and which file it is (the icon beside the name). `window` remembers the window
/// once it is found; until then it is looked up by its title. False: not found yet.
#[allow(unused_variables)]
pub fn show_document(window: &mut usize, title: &str, at: Option<egui::Rect>, path: Option<&std::path::Path>, edited: bool) -> bool {
    #[cfg(target_os = "macos")]
    return imp::show_document(window, title, at, path, edited);
    #[cfg(not(target_os = "macos"))]
    true
}

/// Is this window (its address, from `show_document`) in full screen, or on its way in or out?
/// Hiding it then would leave its full-screen space behind: a black screen.
#[allow(unused_variables)]
pub fn in_full_screen(window: usize) -> bool {
    #[cfg(target_os = "macos")]
    return imp::in_full_screen(window);
    #[cfg(not(target_os = "macos"))]
    false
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
    use crate::lang::tr;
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

            /// A window starts to enter full screen.
            #[unsafe(method(willEnterFullScreen:))]
            fn will_enter_full_screen(&self, note: *mut AnyObject) {
                // SAFETY: the notification's object is the window.
                let w: *mut AnyObject = unsafe { msg_send![note, object] };
                FULL_SCREEN.lock().unwrap().insert(w as usize);
            }

            /// A window has left full screen, the animation included.
            #[unsafe(method(didExitFullScreen:))]
            fn did_exit_full_screen(&self, note: *mut AnyObject) {
                // SAFETY: as above.
                let w: *mut AnyObject = unsafe { msg_send![note, object] };
                FULL_SCREEN.lock().unwrap().remove(&(w as usize));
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

    /// The windows in full screen, from the start of the way in to the end of the way out.
    static FULL_SCREEN: std::sync::Mutex<std::collections::BTreeSet<usize>> = std::sync::Mutex::new(std::collections::BTreeSet::new());

    pub fn in_full_screen(window: usize) -> bool {
        FULL_SCREEN.lock().unwrap().contains(&window)
    }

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
            // The system's own windows (Open, Save…) in Formula's language, not the computer's.
            let code = crate::lang::code();
            let code = if code == "zh-CN" { "zh-Hans" } else { &code };
            let codes = objc2_foundation::NSArray::from_retained_slice(&[objc2_foundation::NSString::from_str(code)]);
            let defaults: *mut AnyObject = msg_send![class!(NSUserDefaults), standardUserDefaults];
            let _: () = msg_send![defaults, setObject: &*codes, forKey: &*objc2_foundation::NSString::from_str("AppleLanguages")];
            let centre: *mut AnyObject = msg_send![class!(NSNotificationCenter), defaultCenter];
            let name = objc2_foundation::NSString::from_str("NSApplicationWillFinishLaunchingNotification");
            let none: *mut AnyObject = std::ptr::null_mut();
            let obs: &AnyObject = h;
            let _: () = msg_send![centre, addObserver: obs, selector: sel!(willFinishLaunching:), name: &*name, object: none];
            for (name, sel) in [
                ("NSWindowWillEnterFullScreenNotification", sel!(willEnterFullScreen:)),
                ("NSWindowDidExitFullScreenNotification", sel!(didExitFullScreen:)),
                // A closed window's address may be used again.
                ("NSWindowWillCloseNotification", sel!(didExitFullScreen:)),
            ] {
                let name = objc2_foundation::NSString::from_str(name);
                let _: () = msg_send![centre, addObserver: obs, selector: sel, name: &*name, object: none];
            }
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
    const TAG_SETTINGS: isize = -3;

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
        // An alert, file or print window waits for its answer first.
        // SAFETY: as above.
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if !app.is_null() {
                let waiting: *mut AnyObject = msg_send![app, modalWindow];
                if !waiting.is_null() {
                    return;
                }
            }
        }
        let fired = match tag {
            TAG_QUIT => Fired::Quit,
            TAG_ABOUT => Fired::About,
            TAG_SETTINGS => Fired::Settings,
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
            (_, Fired::Quit | Fired::About | Fired::Settings) => Some(f.1),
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
        /// The items of the program and Window menus, with their English texts.
        fixed: Vec<(*mut AnyObject, &'static str)>,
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
            // About, a line, Settings… (⌘,), a line: where every Mac program has it.
            let it = ns_item("Settings…", target, TAG_SETTINGS);
            let _: () = msg_send![it, setKeyEquivalent: &*NSString::from_str(",")];
            let _: () = msg_send![menu, insertItem: it, atIndex: 2isize];
            let _: () = msg_send![it, release];
            let sep: *mut AnyObject = msg_send![class!(NSMenuItem), separatorItem];
            let _: () = msg_send![menu, insertItem: sep, atIndex: 3isize];
        }
    }

    /// The items of the program menu and the Window menu, as the window library and
    /// `window_menu` wrote them. In the first ones "formula" is the program file's name.
    const FIXED: &[(&str, &str)] = &[
        ("About formula", txt!("About Formula")),
        ("Settings…", txt!("Settings…")),
        ("Services", txt!("Services")),
        ("Hide formula", txt!("Hide Formula")),
        ("Hide Others", txt!("Hide Others")),
        ("Show All", txt!("Show All")),
        ("Quit formula", txt!("Quit Formula")),
        ("Window", txt!("Window")),
        ("Minimize", txt!("Minimize")),
        ("Zoom", txt!("Zoom")),
        ("Bring All to Front", txt!("Bring All to Front")),
    ];

    /// Those items, with their English texts.
    unsafe fn fixed_items(app: *mut AnyObject, bar: *mut AnyObject) -> Vec<(*mut AnyObject, &'static str)> {
        let mut out = Vec::new();
        unsafe {
            let mut look = |menu: *mut AnyObject| {
                if menu.is_null() {
                    return;
                }
                let n: isize = msg_send![menu, numberOfItems];
                for i in 0..n {
                    let it: *mut AnyObject = msg_send![menu, itemAtIndex: i];
                    let title: *mut NSString = msg_send![it, title];
                    let Some(t) = title.as_ref().map(|t| t.to_string()) else { continue };
                    if let Some((_, english)) = FIXED.iter().find(|(old, _)| old.eq_ignore_ascii_case(&t)) {
                        out.push((it, *english));
                    }
                }
            };
            let first: *mut AnyObject = msg_send![bar, itemAtIndex: 0isize];
            look(msg_send![first, submenu]);
            look(msg_send![app, windowsMenu]);
            look(bar);
        }
        out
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
                        b.fixed = fixed_items(app, bar);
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
                // Something was added, removed or renamed (as when the language changes):
                // write the menus anew.
                for (it, english) in &b.fixed {
                    let title = NSString::from_str(tr(english));
                    let _: () = msg_send![*it, setTitle: &*title];
                    let sub: *mut AnyObject = msg_send![*it, submenu];
                    if !sub.is_null() {
                        let _: () = msg_send![sub, setTitle: &*title];
                    }
                }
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
                                if s.label == tr("Help") {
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

    /// The program's windows that can hold a document.
    unsafe fn document_windows() -> Vec<*mut AnyObject> {
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return Vec::new();
            }
            let windows: *mut AnyObject = msg_send![app, windows];
            if windows.is_null() {
                return Vec::new();
            }
            let n: usize = msg_send![windows, count];
            (0..n)
                .map(|i| -> *mut AnyObject { msg_send![windows, objectAtIndex: i] })
                .filter(|w| {
                    !w.is_null() && {
                        let main: bool = msg_send![*w, canBecomeMainWindow];
                        main
                    }
                })
                .collect()
        }
    }

    pub fn show_document(window: &mut usize, title: &str, at: Option<egui::Rect>, path: Option<&std::path::Path>, edited: bool) -> bool {
        use objc2_foundation::NSRect;
        // SAFETY: plain AppKit messages, on the main thread; a remembered window is used only
        // while the program still lists it.
        unsafe {
            let all = document_windows();
            if !all.iter().any(|w| *w as usize == *window) {
                *window = 0;
                let named: Vec<_> = all
                    .into_iter()
                    .filter(|w| {
                        let t: *mut NSString = msg_send![*w, title];
                        t.as_ref().is_some_and(|t| t.to_string() == title)
                    })
                    .collect();
                // Two files of the same name: the one in this place on the screen.
                let here = |w: &&*mut AnyObject| {
                    let f: NSRect = msg_send![**w, frame];
                    at.is_some_and(|r| (r.min.x - f.origin.x as f32).abs() < 2.0 && (r.width() - f.size.width as f32).abs() < 2.0)
                };
                let found = if named.len() == 1 { named.first() } else { named.iter().find(here) };
                match found {
                    Some(w) => *window = *w as usize,
                    None => return false,
                }
            }
            let w = *window as *mut AnyObject;
            let _: () = msg_send![w, setDocumentEdited: edited];
            let file = NSString::from_str(path.and_then(|p| p.to_str()).unwrap_or(""));
            let _: () = msg_send![w, setRepresentedFilename: &*file];
            true
        }
    }

    pub fn accent_color() -> Option<[u8; 3]> {
        // SAFETY: plain AppKit messages, on the main thread.
        unsafe {
            let c: *mut AnyObject = msg_send![class!(NSColor), controlAccentColor];
            let space: *mut AnyObject = msg_send![class!(NSColorSpace), sRGBColorSpace];
            if c.is_null() {
                return None;
            }
            let c: *mut AnyObject = msg_send![c, colorUsingColorSpace: space];
            if c.is_null() {
                return None;
            }
            let (r, g, b): (f64, f64, f64) = (msg_send![c, redComponent], msg_send![c, greenComponent], msg_send![c, blueComponent]);
            Some([r, g, b].map(|v| (v.clamp(0.0, 1.0) * 255.0).round() as u8))
        }
    }

    pub fn set_appearance(choice: Option<&str>) {
        // SAFETY: plain AppKit messages, on the main thread.
        unsafe {
            let app: *mut AnyObject = msg_send![class!(NSApplication), sharedApplication];
            if app.is_null() {
                return;
            }
            let look: *mut AnyObject = match choice {
                Some("light") => msg_send![class!(NSAppearance), appearanceNamed: &*NSString::from_str("NSAppearanceNameAqua")],
                Some("dark") => msg_send![class!(NSAppearance), appearanceNamed: &*NSString::from_str("NSAppearanceNameDarkAqua")],
                _ => std::ptr::null_mut(),
            };
            let _: () = msg_send![app, setAppearance: look];
        }
    }

    pub fn alert(title: &str, text: &str, warning: bool, buttons: &[(&str, super::AlertButton)]) -> Option<usize> {
        use super::AlertButton;
        // SAFETY: plain AppKit messages, on the main thread (called from drawing, as the file
        // windows are).
        unsafe {
            let a: *mut AnyObject = msg_send![class!(NSAlert), alloc];
            let a: *mut AnyObject = msg_send![a, init];
            if a.is_null() {
                return None;
            }
            let _: () = msg_send![a, setMessageText: &*NSString::from_str(title)];
            let _: () = msg_send![a, setInformativeText: &*NSString::from_str(text)];
            // NSAlertStyleWarning is 0, NSAlertStyleInformational 1.
            let _: () = msg_send![a, setAlertStyle: if warning { 0usize } else { 1usize }];
            for (name, kind) in buttons {
                let b: *mut AnyObject = msg_send![a, addButtonWithTitle: &*NSString::from_str(name)];
                match kind {
                    AlertButton::Default => {}
                    // Set here, as AppKit knows only the English word Cancel.
                    AlertButton::Cancel => {
                        let _: () = msg_send![b, setKeyEquivalent: &*NSString::from_str("\u{1b}")];
                    }
                    AlertButton::Destroy => {
                        let _: () = msg_send![b, setHasDestructiveAction: true];
                        let _: () = msg_send![b, setKeyEquivalent: &*NSString::from_str("d")];
                        let _: () = msg_send![b, setKeyEquivalentModifierMask: 1usize << 20];
                    }
                }
            }
            let answer: isize = msg_send![a, runModal];
            let _: () = msg_send![a, release];
            // NSAlertFirstButtonReturn is 1000.
            usize::try_from(answer - 1000).ok().filter(|k| *k < buttons.len())
        }
    }

    #[link(name = "PDFKit", kind = "framework")]
    unsafe extern "C" {}

    pub fn print_pdf(pdf: &[u8], job: &str) -> Result<bool, String> {
        let failed = || tr("macOS could not read the page").to_string();
        // SAFETY: plain AppKit and PDFKit messages, on the main thread (as for `alert`).
        unsafe {
            let data = objc2_foundation::NSData::with_bytes(pdf);
            let doc: *mut AnyObject = msg_send![class!(PDFDocument), alloc];
            let doc: *mut AnyObject = msg_send![doc, initWithData: &*data];
            if doc.is_null() {
                return Err(failed());
            }
            let info: *mut AnyObject = msg_send![class!(NSPrintInfo), sharedPrintInfo];
            // The drawing in its true size, made smaller only if it doesn't fit the paper
            // (kPDFPrintPageScaleDownToFit), and never turned on the page.
            let op: *mut AnyObject = msg_send![doc, printOperationForPrintInfo: info, scalingMode: 2isize, autoRotate: false];
            if op.is_null() {
                let _: () = msg_send![doc, release];
                return Err(failed());
            }
            let _: () = msg_send![op, setJobTitle: &*NSString::from_str(job)];
            // Paper size and orientation in the same window, so there is no Page Setup.
            let panel: *mut AnyObject = msg_send![op, printPanel];
            let options: usize = msg_send![panel, options];
            let _: () = msg_send![panel, setOptions: options | 1 << 2 | 1 << 3 | 1 << 4];
            let done: bool = msg_send![op, runOperation];
            let _: () = msg_send![doc, release];
            Ok(done)
        }
    }

    pub fn install() {
        // 'aevt' / 'rapp': kCoreEventClass / kAEReopenApplication. SAFETY: the handler lives
        // for the rest of the program, and the selector matches the method above.
        unsafe { handle(handler(), b"aevt", b"rapp", sel!(handleReopen:withReply:)) };
    }
}

/// The window library (winit) can blur what is behind a window, and for that it calls two
/// private macOS functions. The App Store refuses programs that use private functions, and
/// Formula never asks for the blur, so these stand-ins take their place when the program is
/// linked and nothing private is left in it.
#[cfg(target_os = "macos")]
mod no_private_calls {
    use std::ffi::c_void;

    #[unsafe(no_mangle)]
    extern "C" fn CGSMainConnectionID() -> *mut c_void {
        std::ptr::null_mut()
    }

    #[unsafe(no_mangle)]
    extern "C" fn CGSSetWindowBackgroundBlurRadius(_connection: *mut c_void, _window: isize, _radius: i64) -> i32 {
        0
    }
}
