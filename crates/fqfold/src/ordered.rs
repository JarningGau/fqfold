use std::io;
use std::sync::{Mutex, mpsc};
use std::thread;

use crate::FqFoldError;

/// Dispatch blocks from a reader thread and emit their results in order.
/// Bounded channels keep at most one job per worker plus one prefetched job.
/// A stalled reader does not hold up completed output blocks.
pub(crate) fn process_ordered<Job: Send, Output: Send>(
    workers: usize,
    mut read: impl FnMut() -> Result<Option<Job>, FqFoldError> + Send,
    process: impl Fn(Job) -> Result<Output, FqFoldError> + Sync,
    mut write: impl FnMut(Output) -> Result<(), FqFoldError>,
) -> Result<(), FqFoldError> {
    if workers == 1 {
        while let Some(job) = read()? {
            write(process(job)?)?;
        }
        return Ok(());
    }

    let (jobs, queue) = mpsc::sync_channel::<(Job, mpsc::Sender<_>)>(workers);
    let (results, ordered) = mpsc::sync_channel(workers - 1);
    let queue = Mutex::new(queue);
    let process = &process;
    let queue = &queue;
    thread::scope(move |pool| {
        for _ in 0..workers {
            pool.spawn(move || {
                loop {
                    let job = queue.lock().unwrap().recv();
                    let Ok((job, reply)) = job else { break };
                    if reply.send(process(job)).is_err() {
                        break;
                    }
                }
            });
        }
        let reader = pool.spawn(move || {
            while let Some(job) = read()? {
                let (reply, result) = mpsc::channel();
                if results.send(result).is_err() {
                    break;
                }
                jobs.send((job, reply)).map_err(worker_stopped)?;
            }
            Ok(())
        });
        let written = (|| {
            for result in ordered {
                write(result.recv().map_err(worker_stopped)??)?;
            }
            Ok(())
        })();
        let read_result = reader.join().unwrap();
        written.and(read_result)
    })
}

fn worker_stopped(_: impl std::fmt::Display) -> FqFoldError {
    io::Error::other("archive worker stopped unexpectedly").into()
}
