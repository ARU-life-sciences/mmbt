//! Work done on several threads, results written in order.

use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::sync::{Condvar, Mutex, mpsc};

/// Runs `work(i, buf)` for every `i` in `0..n` on up to `threads`
/// threads, each filling a byte buffer, and hands the buffers to `sink`
/// on the calling thread in order of `i`, so the output is the same
/// whatever the thread count. At most twice `threads` buffers exist at
/// once, and they are reused. If `sink` fails, no more work starts and
/// its error is returned.
pub fn ordered<W, S, E>(n: usize, threads: usize, work: W, mut sink: S) -> Result<(), E>
where
    W: Fn(usize, &mut Vec<u8>) + Sync,
    S: FnMut(&[u8]) -> Result<(), E>,
{
    if threads <= 1 || n <= 1 {
        let mut buf = Vec::new();
        for i in 0..n {
            buf.clear();
            work(i, &mut buf);
            sink(&buf)?;
        }
        return Ok(());
    }
    let window = threads * 2;
    let next = AtomicUsize::new(0);
    let stop = AtomicBool::new(false);
    // how many buffers have been written; a worker waits until its index
    // is within the window
    let written = Mutex::new(0usize);
    let moved = Condvar::new();
    let pool: Mutex<Vec<Vec<u8>>> = Mutex::new(Vec::new());
    let (tx, rx) = mpsc::channel::<(usize, Vec<u8>)>();
    std::thread::scope(|sc| {
        for _ in 0..threads.min(n) {
            let tx = tx.clone();
            let (next, stop, written, moved, pool, work) = (&next, &stop, &written, &moved, &pool, &work);
            sc.spawn(move || {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n || stop.load(Ordering::Relaxed) {
                        break;
                    }
                    {
                        let mut w = written.lock().unwrap_or_else(|e| e.into_inner());
                        while i >= *w + window && !stop.load(Ordering::Relaxed) {
                            w = moved.wait(w).unwrap_or_else(|e| e.into_inner());
                        }
                    }
                    if stop.load(Ordering::Relaxed) {
                        break;
                    }
                    let mut buf = pool.lock().unwrap_or_else(|e| e.into_inner()).pop().unwrap_or_default();
                    buf.clear();
                    work(i, &mut buf);
                    if tx.send((i, buf)).is_err() {
                        break;
                    }
                }
            });
        }
        drop(tx);
        let mut slots: Vec<Option<Vec<u8>>> = (0..window).map(|_| None).collect();
        let mut done = 0;
        let mut res = Ok(());
        while done < n {
            // every worker ended (a panic is passed on when the scope ends)
            let Ok((i, buf)) = rx.recv() else { break };
            slots[i % window] = Some(buf);
            while done < n {
                let Some(b) = slots[done % window].take() else { break };
                if let Err(e) = sink(&b) {
                    res = Err(e);
                    stop.store(true, Ordering::Relaxed);
                }
                pool.lock().unwrap_or_else(|e| e.into_inner()).push(b);
                done += 1;
                *written.lock().unwrap_or_else(|e| e.into_inner()) = done;
                moved.notify_all();
                if res.is_err() {
                    break;
                }
            }
            if res.is_err() {
                break;
            }
        }
        stop.store(true, Ordering::Relaxed);
        moved.notify_all();
        res
    })
}

/// Runs `work(i)` for every `i` in `0..n` on up to `threads` threads, in
/// no particular order. Tasks are taken in index order, so put the
/// biggest first.
pub fn each<W: Fn(usize) + Sync>(n: usize, threads: usize, work: W) {
    if threads <= 1 || n <= 1 {
        (0..n).for_each(work);
        return;
    }
    let next = AtomicUsize::new(0);
    std::thread::scope(|sc| {
        for _ in 0..threads.min(n) {
            sc.spawn(|| {
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= n {
                        break;
                    }
                    work(i);
                }
            });
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ordered_keeps_order() {
        for threads in [1, 2, 3, 8] {
            let mut out = Vec::new();
            ordered(
                1000,
                threads,
                |i, b| {
                    // uneven work, so buffers finish out of order
                    if i % 7 == 0 {
                        std::thread::sleep(std::time::Duration::from_micros(200));
                    }
                    b.extend_from_slice(format!("{i}\n").as_bytes());
                },
                |b| {
                    out.extend_from_slice(b);
                    Ok::<(), ()>(())
                },
            )
            .unwrap();
            let want: String = (0..1000).map(|i| format!("{i}\n")).collect();
            assert_eq!(String::from_utf8(out).unwrap(), want, "threads {threads}");
        }
    }

    #[test]
    fn ordered_stops_on_error() {
        let mut seen = 0;
        let r = ordered(
            10_000,
            4,
            |i, b| b.push(i as u8),
            |_| {
                seen += 1;
                if seen == 5 { Err("closed") } else { Ok(()) }
            },
        );
        assert_eq!(r, Err("closed"));
        assert_eq!(seen, 5);
    }

    #[test]
    fn each_runs_everything_once() {
        let hits: Vec<AtomicUsize> = (0..500).map(|_| AtomicUsize::new(0)).collect();
        each(500, 6, |i| {
            hits[i].fetch_add(1, Ordering::Relaxed);
        });
        assert!(hits.iter().all(|h| h.load(Ordering::Relaxed) == 1));
    }
}
