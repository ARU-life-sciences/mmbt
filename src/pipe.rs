//! Moving work through threads as a stream: a pool of threads that runs
//! tasks, slots that hand results on in order (and hold back whoever makes
//! them from getting too far ahead), and a flag that stops everything.

use std::collections::VecDeque;
use std::panic::{AssertUnwindSafe, catch_unwind, resume_unwind};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Condvar, Mutex, MutexGuard};
use std::time::Duration;

/// How long a waiting thread sleeps before it looks at the halt flag again
/// (a wait also ends when it is woken).
const TICK: Duration = Duration::from_millis(10);

pub(crate) fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(|e| e.into_inner())
}

fn wait<'a, T>(cv: &Condvar, g: MutexGuard<'a, T>) -> MutexGuard<'a, T> {
    match cv.wait_timeout(g, TICK) {
        Ok((g, _)) => g,
        Err(e) => e.into_inner().0,
    }
}

/// Set when any part of a pipeline fails or panics: every wait then ends.
#[derive(Default)]
pub(crate) struct Halt(AtomicBool);

impl Halt {
    pub(crate) fn set(&self) {
        self.0.store(true, Ordering::SeqCst);
    }

    pub(crate) fn is_set(&self) -> bool {
        self.0.load(Ordering::SeqCst)
    }
}

/// Sets the halt flag if the thread it lives on panics, so that the
/// threads waiting on that one stop instead of waiting for ever.
pub(crate) struct HaltOnPanic<'h>(pub(crate) &'h Halt);

impl Drop for HaltOnPanic<'_> {
    fn drop(&mut self) {
        if std::thread::panicking() {
            self.0.set();
        }
    }
}

/// Work for the pool.
pub(crate) type Task<'s> = Box<dyn FnOnce() + Send + 's>;

/// Tasks run, in the order given, by the threads that call
/// [`Pool::work`].
pub(crate) struct Pool<'s> {
    q: Mutex<(VecDeque<Task<'s>>, bool)>,
    cv: Condvar,
    halt: &'s Halt,
}

impl<'s> Pool<'s> {
    pub(crate) fn new(halt: &'s Halt) -> Pool<'s> {
        Pool { q: Mutex::new((VecDeque::new(), false)), cv: Condvar::new(), halt }
    }

    pub(crate) fn submit(&self, t: Task<'s>) {
        lock(&self.q).0.push_back(t);
        self.cv.notify_one();
    }

    /// Runs tasks until the pool is closed and empty (once halted, tasks
    /// are dropped unrun). A task that panics halts the pipeline, and the
    /// panic goes on in this thread.
    pub(crate) fn work(&self) {
        loop {
            let t = {
                let mut g = lock(&self.q);
                loop {
                    if let Some(t) = g.0.pop_front() {
                        break t;
                    }
                    if g.1 || self.halt.is_set() {
                        return;
                    }
                    g = wait(&self.cv, g);
                }
            };
            if self.halt.is_set() {
                continue;
            }
            if let Err(p) = catch_unwind(AssertUnwindSafe(t)) {
                self.halt.set();
                resume_unwind(p);
            }
        }
    }

    /// No more tasks: the workers return once the queue is empty.
    pub(crate) fn close(&self) {
        lock(&self.q).1 = true;
        self.cv.notify_all();
    }
}

/// Results numbered 0, 1, 2, ..., made in any order and taken in order.
pub(crate) struct Slots<'h, T> {
    m: Mutex<SlotState<T>>,
    cv: Condvar,
    halt: &'h Halt,
}

struct SlotState<T> {
    /// the number of the next item to take
    base: u64,
    items: VecDeque<Option<T>>,
    /// how many items there are, once known
    end: u64,
}

impl<'h, T> Slots<'h, T> {
    pub(crate) fn new(halt: &'h Halt) -> Slots<'h, T> {
        Slots { m: Mutex::new(SlotState { base: 0, items: VecDeque::new(), end: u64::MAX }), cv: Condvar::new(), halt }
    }

    /// Puts item `seq`.
    pub(crate) fn put(&self, seq: u64, t: T) {
        let mut g = lock(&self.m);
        if seq >= g.base {
            let i = (seq - g.base) as usize;
            while g.items.len() <= i {
                g.items.push_back(None);
            }
            g.items[i] = Some(t);
        }
        drop(g);
        self.cv.notify_all();
    }

    /// There are `n` items in all.
    pub(crate) fn finish(&self, n: u64) {
        lock(&self.m).end = n;
        self.cv.notify_all();
    }

    /// The next item, waiting for it to be made; `None` after the last
    /// one, or when halted.
    pub(crate) fn take(&self) -> Option<T> {
        let mut g = lock(&self.m);
        loop {
            if self.halt.is_set() {
                return None;
            }
            if matches!(g.items.front(), Some(Some(_))) {
                let t = g.items.pop_front().flatten();
                g.base += 1;
                drop(g);
                self.cv.notify_all();
                return t;
            }
            if g.base >= g.end {
                return None;
            }
            g = wait(&self.cv, g);
        }
    }

    /// Whether the pipeline was halted.
    pub(crate) fn halted(&self) -> bool {
        self.halt.is_set()
    }

    /// The pipeline's halt flag.
    pub(crate) fn halt(&self) -> &'h Halt {
        self.halt
    }

    /// Waits until item `seq` may be made: fewer than `ahead` items before
    /// it are still to be taken. False when halted.
    pub(crate) fn room(&self, seq: u64, ahead: u64) -> bool {
        let mut g = lock(&self.m);
        loop {
            if self.halt.is_set() {
                return false;
            }
            if seq < g.base + ahead {
                return true;
            }
            g = wait(&self.cv, g);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn slots_hand_on_in_order() {
        let halt = Halt::default();
        // declared before the pool, whose tasks borrow it
        let slots: Slots<u64> = Slots::new(&halt);
        let pool = Pool::new(&halt);
        let got = std::thread::scope(|s| {
            for _ in 0..4 {
                s.spawn(|| pool.work());
            }
            let (pool, slots) = (&pool, &slots);
            s.spawn(move || {
                for i in 0..500u64 {
                    assert!(slots.room(i, 8));
                    pool.submit(Box::new(move || {
                        if i % 7 == 0 {
                            std::thread::sleep(Duration::from_micros(100));
                        }
                        slots.put(i, i * 3);
                    }));
                }
                slots.finish(500);
            });
            let mut got = Vec::new();
            while let Some(x) = slots.take() {
                got.push(x);
            }
            pool.close();
            got
        });
        assert_eq!(got, (0..500).map(|i| i * 3).collect::<Vec<_>>());
    }

    #[test]
    fn halt_ends_waits() {
        let halt = Halt::default();
        let slots: Slots<u8> = Slots::new(&halt);
        std::thread::scope(|s| {
            s.spawn(|| {
                std::thread::sleep(Duration::from_millis(30));
                halt.set();
            });
            assert_eq!(slots.take(), None);
            assert!(!slots.room(100, 1));
        });
    }

    #[test]
    fn a_panic_ends_waits_and_idle_workers() {
        let halt = Halt::default();
        let slots: Slots<u8> = Slots::new(&halt);
        let pool = Pool::new(&halt);
        let panicked = std::thread::scope(|s| {
            // workers with nothing to do, never closed: halting ends them
            for _ in 0..2 {
                s.spawn(|| pool.work());
            }
            let t = s.spawn(|| {
                let _guard = HaltOnPanic(&halt);
                std::thread::sleep(Duration::from_millis(30));
                panic!("a stage fails");
            });
            // waits on the stage that panicked end instead of hanging
            assert_eq!(slots.take(), None);
            t.join().is_err()
        });
        assert!(panicked && halt.is_set());
    }
}
