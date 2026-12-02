# HOWTO: Idioms useful for gattaca2

2026-October


## Environment

Ensure you have gnu parallel and a modern version of GNU make in your path by puttin this in your .bashrc or .bash_profile. These are the `module load` commands that I use:

```
module load conda
module load slurm
module load git
module load parallel
module load gmake/4.4.1 | cat # turns off PAGER
module load dakota
```

So you should be able to successfully do:

```
turmon@gattaca2-hn1: /projects/exo_yield/Sandbox/hwo
$ make --version
GNU Make 4.4.1
[...]

turmon@gattaca2-hn1: /projects/exo_yield/Sandbox/hwo
$ parallel --version
GNU parallel 20230922
[...]
```


## Sandboxes

In principle there are 3 separate sandboxes:

```
/projects/exo_yield/Sandbox/hwo
/scratch-jpl/exo-yield/Sandbox/hwo/
/scratch-edge/exo-yield/Sandbox/hwo/
```

Note the annoying detail that `exo_yield` is on `/projects`, but
`exo-yield` is on the scratch directories.

We started out using the ones on `/scratch`, but more recently centralizing
on `/projects` has been easier.

If you are logged in to "basic gattaca" (`gattaca2.jpl.nasa.gov`), then
`/scratch/...` itself maps to `/scratch-jpl/...`, but if you log on to
`gattaca2-edge.jpl.nasa.gov`, it will map to `/scratch-edge/...`.

Finally, if you intend to use `/projects`, then logging in to "basic
gattaca" is best.


## Modes of running

Recall that you can run commands by 3 methods:
  1. On the head node, by just giving the command (discouraged, but possible for short commands)
  2. In interactive-slurm mode, with `srun <opts> command`
  3. In batch-slurm mode, with `sbatch <opts> script-file`
  
Method 1 can be used for `make` and other commands, especially 
`make ... html-only` which is very lightweight.  The advantage is that they
run at once (not on the cluster via slurm).

The head node implements usage limits, and you may hit them, especially
with numerical commands like `make ... reduce`. Sometimes, depending on the
error message, try a prefix setting limits, like:

```
RLIMIT_NPROC=4 OPENBLAS_NUM_THREADS=1 make ...
```

This will limit the greediness of your job. (This construct simply sets the
shell variables to those small values for that one command. Then, deep in the
multithreading internals of the command, those environment variables will be
read and a more modest multithreading will be attempted.)

Moving on, method 2 will pause while the job runs, while method 3 will
return right away and queue the job in the script file. 

Typical `sbatch` usage does require a separate script file that you need to
compose, whereas with `srun` you can just provide the command. So I use
`srun` a lot below.

To see how a batch job is going:

```
squeue         # JPL cluster queue
squeue -M edge # edge cluster queue (separate, less crowded)
squeue --me    # just my jobs
```


## Creating ensembles

I use `add-sims.sh` for this. *You need to be in a virtual environment.*

To initialize cache files:

```
srun -c 1 --mem-per-cpu=8G add-sims.sh Scripts/s_DRM.json =0
```

The `-c 1` says "I need one core" (this is the default) and `--mem-per-cpu` 
sets its memory. If you get an "oom" error, you will need to bump it up.

(Note that `-n` is different than `-c`! You want `-c`.)

To produce an ensemble, with 32-way parallelism:

```
srun -c 32 --mem-per-cpu=8G add-sims.sh -P -j 32 Scripts/s_DRM.json Experiments/seed100.txt
```

This is asking for 32-way parallelism (`-c 32`), and (separately) telling
`add-sims.sh` to take advantage of these 32 cores.  Without
`--mem-per-cpu`, your 32 cores will not have enough memory for 32
jobs. Also, since 32 does not go evenly into 100, the above may leave room
for improvement. Experiment!

The `-P` is cosmetic: `add-sims.sh` will tell `parallel` to not output
progress information, which tends to be messy/unintelligible in a multi-job
run.

If the cluster is not heavily used, you can up the parallelism count and
finish faster.


## Reducing emsembles

You can use similar tricks to speed up reductions. Note that `make ... html` will 
automatically perform the reduction, so the second line below is perhaps most useful.
Since reduction is multi-threaded, more cores will finish faster. I used 8 below:

```
srun -c 8 --mem-per-cpu=4G make S=Scripts/temp.json reduce
srun -c 8 --mem-per-cpu=4G make S=Scripts/temp.json html
```

But you can also just keep it basic with:
```
srun make S=sims/temp.json html
```

I have also played with using the `-edge` cluster when the JPL cluster
is busy:
```
srun -M edge -c40 --mem-per-cpu=6G make S=sims/temp.json html
```

Timelines are embarassingly parallel, so you can:
```
srun -c 5 --mem-per-cpu=4G make -j5 S=sims/test Yokohama_Extended.fam/Trials-EAC1.fam/Noisefree-v365.exp/s_YX_VIS_D7.8_iwa038_C5.21e-10_nf1.25e-13_tput0.37__Nfree obs-timeline-5
```

This tells `make` to run all 5 at once (`make` already knows that the
jobs are not inter-dependent). It also tells `srun` to give the job 5
cores. You don't have to do the latter, but if you don't, the 5 jobs
created by `make` will fight for the one core you gave `srun`.


## Batch jobs

I use `exp-add-sims.sh` for batch submission, and I advocate for adopting
something like it. It has a single rough edge for use on `/projects`
right now, so it's not OK for general use.

If you don't want to use `sbatch`, you can also use `srun`, put it in
the background (with ctrl-Z and `bg`), and then `disown` the job if you 
need to log out or want to walk away.


## HTML Server

Check HTML server status with:
```
make html-status
```

Three servers are running on gattaca, pointing to the three Sandbox areas
noted above. The `/projects` server is listening on port 8090 of gattaca2.

If `gattaca2` goes down, an entry in my (personal) crontab will automatically
check on (and restart if needed) the server every 15 minutes.

If for some reason the crontab fails, and you want to restart the server, use:
```
make html-ensure  # or
make html-start
```

If there's a technical issue because the server registered to me is running,
taking up port 8090, then look at `util/html-serve.sh` and give it a different
port with the `-p NNNN` option. The `Makefile` gives the vanilla usage pattern.



