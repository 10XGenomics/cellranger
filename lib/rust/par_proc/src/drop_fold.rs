//! Per-worker accumulator plumbing for the `parallel_map_scoped_custom` engine.
//!
//! `pariter` clones the worker closure once per worker but offers no `fold`, so
//! there is no built-in way to hand each worker's accumulator back to the caller
//! after the parallel scope ends. [`DropFoldShard`] closes that gap with a
//! drop-trick: the closure captures a shard by move, `pariter` clones it per
//! worker, and each worker hands its accumulated state back through a shared
//! sink on `Drop`. After the scope the caller folds the collected states with
//! [`ShardSink::fold`].

use anyhow::Result;
use std::sync::{Arc, Mutex};

/// An accumulator that can absorb another instance of itself.
///
/// Implementations must be commutative and associative: [`ShardSink::fold`]
/// merges per-worker states in an unspecified order, so the result must not
/// depend on that order.
pub trait Merge {
    /// Fold `other` into `self`. An error, for example from an accumulator
    /// that spills to disk, aborts the fold.
    fn merge(&mut self, other: Self) -> Result<()>;
}

/// A per-worker accumulator that hands its state back on `Drop`.
///
/// Create one with [`DropFoldShard::new`], capture it by move in the worker
/// closure, and reach its accumulator through [`DropFoldShard::state_mut`].
/// `pariter` clones the closure — and thus this shard — once per worker. Every
/// shard, including the original, starts from a fresh state built by the
/// shard's initializer, so no worker's state is ever a copy of another's. When
/// each worker finishes, its shard is dropped and pushes its state into the
/// shared sink so [`ShardSink::fold`] can combine them after the scope.
pub struct DropFoldShard<A> {
    // `Option` so the state can be taken out on `Drop`.
    state: Option<A>,
    init: Arc<dyn Fn() -> A + Send + Sync>,
    sink: Arc<Mutex<Vec<A>>>,
}

impl<A> Clone for DropFoldShard<A> {
    fn clone(&self) -> Self {
        Self {
            state: Some((self.init)()),
            init: Arc::clone(&self.init),
            sink: Arc::clone(&self.sink),
        }
    }
}

impl<A> DropFoldShard<A> {
    /// Create a shard whose state, and that of each of its clones, is built by
    /// `init`, plus the [`ShardSink`] that collects every shard's state.
    ///
    /// Move the shard into the worker closure and keep the sink on the calling
    /// thread; call [`ShardSink::fold`] only after the parallel scope has ended.
    pub fn new(init: impl Fn() -> A + Send + Sync + 'static) -> (Self, ShardSink<A>) {
        let sink: Arc<Mutex<Vec<A>>> = Arc::default();
        let shard = Self {
            state: Some(init()),
            init: Arc::new(init),
            sink: Arc::clone(&sink),
        };
        (shard, ShardSink(sink))
    }

    /// Mutable access to this worker's accumulator.
    pub fn state_mut(&mut self) -> &mut A {
        self.state
            .as_mut()
            .expect("shard state is only taken on Drop")
    }
}

impl<A> Drop for DropFoldShard<A> {
    fn drop(&mut self) {
        let Some(state) = self.state.take() else {
            return;
        };
        let Ok(mut guard) = self.sink.lock() else {
            // Mutex poisoned ⇒ a worker panicked and we are crashing anyway;
            // drop this state rather than compounding the panic.
            return;
        };
        guard.push(state);
    }
}

/// Collects the states handed back by every [`DropFoldShard`] clone.
///
/// Hold this on the calling thread across the parallel scope, then call
/// [`ShardSink::fold`] once the scope has ended and all worker shards have been
/// dropped.
pub struct ShardSink<A>(Arc<Mutex<Vec<A>>>);

impl<A: Merge> ShardSink<A> {
    /// Merge every worker's accumulator into one.
    ///
    /// Returns `Ok(None)` if no shard was ever dropped (i.e. no state was
    /// produced). Stops at, and returns, the first error from [`Merge::merge`].
    ///
    /// # Panics
    ///
    /// Must be called after the parallel scope has ended; otherwise a shard may
    /// still hold a reference to the sink and this panics.
    pub fn fold(self) -> Result<Option<A>> {
        let mut states = Arc::try_unwrap(self.0)
            .ok()
            .expect("all worker threads should have terminated, leaving one sink reference")
            .into_inner()
            .unwrap()
            .into_iter();
        let Some(mut acc) = states.next() else {
            return Ok(None);
        };
        for state in states {
            acc.merge(state)?;
        }
        Ok(Some(acc))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    impl Merge for Vec<u32> {
        fn merge(&mut self, other: Self) -> Result<()> {
            self.extend(other);
            Ok(())
        }
    }

    #[test]
    fn test_every_shard_starts_fresh_and_is_folded_once() -> Result<()> {
        let (mut original, sink) = DropFoldShard::new(Vec::<u32>::new);
        let mut worker = original.clone();
        assert!(worker.state_mut().is_empty());
        worker.state_mut().push(1);
        let mut second = worker.clone();
        assert!(second.state_mut().is_empty());
        second.state_mut().push(2);
        original.state_mut().push(3);
        drop((original, worker, second));

        let mut folded = sink.fold()?.unwrap();
        folded.sort_unstable();
        assert_eq!(folded, [1, 2, 3]);
        Ok(())
    }

    #[test]
    fn test_unused_original_shard_folds_to_fresh_state() -> Result<()> {
        let (original, sink) = DropFoldShard::new(Vec::<u32>::new);
        drop(original);
        assert_eq!(sink.fold()?, Some(Vec::new()));
        Ok(())
    }
}
