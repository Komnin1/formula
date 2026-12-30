//! Names are read and worked out in a thread of their own. An error in there gives no name, where
//! it would close the app otherwise; a name that takes too long is given up; and a deep name has
//! more room than the window's own thread offers (1 MB on Windows). The thread stays, for what
//! the namer remembers (rings, groups already named) makes the next name quick.

use crate::{doc::Doc, localname, names};
use std::sync::{Mutex, mpsc};
use std::time::Duration;

/// The thread's name: an error in it is no crash of the app (see `recover`).
pub const THREAD: &str = "names";

/// The longest a name may take. (Nearly all take a few thousandths of a second.)
pub const LIMIT: Duration = Duration::from_secs(20);

type Work = Box<dyn FnOnce() + Send>;

/// The systematic and the usual name.
type Names = (Option<String>, Option<String>);

/// What `work` gives; None after an error in it, or when it takes longer than `limit`.
pub fn apart<T: Send + 'static>(limit: Duration, work: impl FnOnce() -> T + Send + 'static) -> Option<T> {
    static WORKER: Mutex<Option<mpsc::Sender<Work>>> = Mutex::new(None);
    // (Asked for from within: the thread can't wait for itself.)
    if std::thread::current().name() == Some(THREAD) {
        return Some(work());
    }
    let (give, get) = mpsc::channel();
    let mut work: Work = Box::new(move || {
        let _ = give.send(work());
    });
    let mut worker = WORKER.lock().unwrap_or_else(|e| e.into_inner());
    loop {
        if let Some(w) = worker.as_ref() {
            match w.send(work) {
                Ok(()) => break,
                Err(back) => work = back.0,
            }
        }
        let (send, jobs) = mpsc::channel::<Work>();
        std::thread::Builder::new().name(THREAD.into()).stack_size(64 << 20).spawn(move || jobs.iter().for_each(|w| w())).ok()?;
        *worker = Some(send);
    }
    let out = get.recv_timeout(limit).ok();
    if out.is_none() {
        // The next name gets a new thread, with nothing left over from this one.
        *worker = None;
    }
    out
}

/// A typed name read (see `names::typed_name`).
pub fn typed_name(name: &str) -> Result<Doc, bool> {
    let name = name.to_string();
    apart(LIMIT, move || names::typed_name(&name)).unwrap_or(Err(false))
}

/// The names of a structure in English, and in the language chosen.
pub fn structure_names(d: &Doc) -> (Names, Names) {
    let d = d.clone();
    apart(LIMIT, move || {
        let english = names::structure_names(&d);
        let local = match localname::current() {
            Some(g) => localname::names(Some(g), || names::structure_names(&d)),
            None => english.clone(),
        };
        (english, local)
    })
    .unwrap_or_default()
}

/// How deep names may be read within names, "ethyl" within "2-ethylphenyl" within the whole.
/// (The deepest of 45,000 names needs nine levels.)
const DEEP: usize = 40;

thread_local! {
    /// How many names this thread is reading within one another, and whether one went too deep.
    static LEVEL: std::cell::Cell<(usize, bool)> = const { std::cell::Cell::new((0, false)) };
}

/// Whether the name being read is given up because names in it went too deep.
pub(crate) fn too_deep() -> bool {
    LEVEL.with(|l| l.get().1)
}

/// A name read within another, for as long as this lives.
pub(crate) struct Level;

impl Level {
    /// None where names go too deep: a rewriting that leads back to itself would fill the stack,
    /// and nothing can catch that. The whole name is given up then, not only this part of it.
    pub(crate) fn down() -> Option<Level> {
        LEVEL.with(|l| {
            let (n, over) = l.get();
            if over || n >= DEEP {
                l.set((n, true));
                return None;
            }
            l.set((n + 1, false));
            Some(Level)
        })
    }
}

impl Drop for Level {
    fn drop(&mut self) {
        LEVEL.with(|l| {
            let (n, over) = l.get();
            l.set((n - 1, over && n > 1));
        });
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn an_error_or_a_slow_name_gives_no_name_and_the_next_one_is_worked_out() {
        assert_eq!(apart(LIMIT, || 1), Some(1));
        assert_eq!(apart(LIMIT, || -> u8 { panic!("tried on purpose") }), None);
        assert_eq!(apart(LIMIT, || 2), Some(2));
        let slow = || {
            std::thread::sleep(Duration::from_millis(400));
            3
        };
        assert_eq!(apart(Duration::from_millis(20), slow), None);
        assert_eq!(apart(LIMIT, || apart(LIMIT, || 4)), Some(Some(4)));
    }

    #[test]
    fn a_name_that_leads_back_to_itself_is_given_up() {
        fn down(n: usize) -> Option<usize> {
            let _level = Level::down()?;
            if n == 0 { Some(0) } else { down(n - 1) }
        }
        // (Two ways at each level, and neither is gone over again after the limit.)
        fn round(calls: &mut usize) -> Option<usize> {
            *calls += 1;
            let _level = Level::down()?;
            round(calls).or_else(|| round(calls))
        }
        let mut calls = 0;
        assert_eq!((round(&mut calls), calls), (None, 2 * DEEP + 1));
        // The next name starts afresh.
        assert_eq!(down(DEEP - 1), Some(0));
        assert_eq!(down(DEEP), None);
        assert_eq!(down(0), Some(0));
        assert!(typed_name("N-butylthiophosphoric triamidylthiophosphoric triamide").is_err());
        assert!(typed_name("1,4-phenylene bis(").is_err());
        // (A page of names.)
        assert!(typed_name(&"\"ethyl 4-bromobenzoate\", \"4-bromobenzoic acid\", ".repeat(20)).is_err());
        assert!(typed_name(&"1,".repeat(1000)).is_err());
        assert!(typed_name("1,4-phenylene bis(chloroacetate)").is_ok());
    }

    #[test]
    fn names_are_the_same_in_a_thread_of_their_own() {
        for name in ["2-chlorobutanoic acid", "4′-chlorochalcone", "caffeine"] {
            let d = typed_name(name).unwrap_or_else(|_| panic!("{name}"));
            assert!(names::same_structure(&d, &names::typed_name(name).ok().unwrap()), "{name}");
            assert_eq!(structure_names(&d).0, names::structure_names(&d), "{name}");
        }
        assert_eq!(typed_name("no such name").err(), Some(false));
        // (A place left open that can't be drawn: the app says so.)
        assert_eq!(typed_name("bromoxyzene").err(), names::typed_name("bromoxyzene").err());
    }

    /// Names that once closed the app.
    #[test]
    fn broken_names_are_refused() {
        for name in ["ethyl N-(benzenesulfonyl[)benzenesulfonimidate", "3″,4-dimethoxychalcone", "2″-chlorochalcone"] {
            assert!(names::typed_name(name).is_err(), "{name}");
        }
    }
}
