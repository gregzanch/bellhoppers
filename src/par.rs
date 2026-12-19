//! Thin layer over rayon so that the crate also builds (single-threaded) without it.

/// Runs `body` with at most `threads` worker threads (`None` = rayon's global pool).
pub fn with_threads<R: Send>(threads: Option<usize>, body: impl FnOnce() -> R + Send) -> R {
    #[cfg(feature = "parallel")]
    {
        if let Some(n) = threads {
            if let Ok(pool) = rayon::ThreadPoolBuilder::new().num_threads(n.max(1)).build() {
                return pool.install(body);
            }
        }
        body()
    }
    #[cfg(not(feature = "parallel"))]
    {
        let _ = threads;
        body()
    }
}

/// Number of worker threads the current context will use.
pub fn num_threads() -> usize {
    #[cfg(feature = "parallel")]
    {
        rayon::current_num_threads()
    }
    #[cfg(not(feature = "parallel"))]
    {
        1
    }
}

/// Calls `f( &mut state, i )` for every `i in 0..n`, in parallel, with one lazily created
/// `state` per worker thread; returns the states that were created.
///
/// Work is handed out one index at a time, because beams differ a lot in cost.
pub fn fold_indices<T, I, F>(n: usize, init: I, f: F) -> Vec<T>
where
    T: Send,
    I: Fn() -> T + Sync,
    F: Fn(&mut T, usize) + Sync,
{
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        use std::sync::Mutex;
        let nt = rayon::current_num_threads().max(1);
        // one slot per worker, plus one for a caller that is not a pool thread
        let slots: Vec<Mutex<Option<T>>> = (0..nt + 1).map(|_| Mutex::new(None)).collect();
        (0..n).into_par_iter().with_max_len(1).for_each(|i| {
            let k = rayon::current_thread_index().map(|k| k.min(nt - 1)).unwrap_or(nt);
            let mut guard = slots[k].lock().unwrap_or_else(|e| e.into_inner());
            let state = guard.get_or_insert_with(&init);
            f(state, i);
        });
        slots.into_iter().filter_map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner())).collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        let mut state = init();
        for i in 0..n {
            f(&mut state, i);
        }
        vec![state]
    }
}

/// Maps `0..n` to a vector of results (in index order), in parallel, with one scratch
/// `state` per worker.
pub fn map_indices<T, R, I, F>(n: usize, init: I, f: F) -> Vec<R>
where
    R: Send,
    I: Fn() -> T + Sync + Send,
    F: Fn(&mut T, usize) -> R + Sync + Send,
{
    #[cfg(feature = "parallel")]
    {
        use rayon::prelude::*;
        (0..n).into_par_iter().with_max_len(1).map_init(init, |s, i| f(s, i)).collect()
    }
    #[cfg(not(feature = "parallel"))]
    {
        let mut state = init();
        (0..n).map(|i| f(&mut state, i)).collect()
    }
}
