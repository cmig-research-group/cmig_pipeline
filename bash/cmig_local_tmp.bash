#!/bin/bash
#
# cmig_local_tmp.bash: run a cluster job's command with its modules'
#   temporary directories in a per-job folder on node-local disk, or remove
#   the leftover folders of jobs that ended (--sweep)
#
# Usage:
#   cmig_local_tmp.bash [options] -- command [args]
#   cmig_local_tmp.bash --sweep LISTFILE
#
# Run: the folder is {area}/cmig_<user>/jobs/{host}_{jobid}; area /tmp under
#   Slurm (brightcluster1, the root filesystem), /scratch under SGE. First,
#   this host's folders older than --max_age_hours are removed (jobs killed
#   before their own cleanup). The command runs with "--<tmp_arg> <folder>"
#   added (a singularity or apptainer exec, with -B <area> where the area
#   is not /tmp) only where:
#     free GB on the area minus --need_gb is at least the floor (--floor_gb;
#       default 100 under Slurm, 50 under SGE), and
#     fewer than --max_jobs folders of this host are left in jobs/;
#   else it runs unchanged (the modules' temporary directories in their
#   output directories). The choice is echoed to the job's log. The folder
#   is removed at the end, and on SIGTERM (Slurm's time limit or scancel,
#   30 s before SIGKILL), SIGINT or SIGHUP, after the command has stopped;
#   a SIGKILL leaves it, for the start of a later job or the sweep.
#   Outside a cluster job (no SLURM_JOB_ID or JOB_ID) the command runs
#   unchanged.
#
# Sweep (a job pinned to a node): removes this host's jobs/{host}_{jobid}
#   folders whose job id is not listed in LISTFILE (the user's jobs in the
#   queue, one id per line, made on the head node) and which were last
#   changed an hour or more before LISTFILE was written (not a job started
#   after the list was made, with a margin for the node's clock running
#   behind); never anything else in cmig_<user> (e.g. the MATLAB Runtime
#   cache).
#
# Options:
#   --tmp_arg NAME       the command's option naming the folder
#                        (default: tmp_rootdir)
#   --need_gb N          the job's peak use of the folder (default: 25)
#   --floor_gb N         free GB left at the least (default: 100 Slurm, 50 SGE)
#   --max_jobs N         local-tmp folders on the host at most (default: 12)
#   --max_age_hours N    a folder older than this is a leftover (default: 120,
#                        brightcluster1's default time limit)
#   --area DIR           node-local area (default: /tmp Slurm, /scratch SGE)
#
# Exit status: the command's (128 + the signal number after a signal).
#
# Created:  11/30/2026 by Don Hagler
# Last Mod: 11/30/2026 by Don Hagler
#

tmp_arg=tmp_rootdir
need_gb=25
floor_gb=
max_jobs=12
max_age_hours=120
area=
sweep_list=

usage() { sed -n '2,46p' "$0" | sed 's/^# \{0,1\}//'; }

while [ $# -gt 0 ]; do
  case "$1" in
    --tmp_arg) tmp_arg=$2; shift 2 ;;
    --need_gb) need_gb=$2; shift 2 ;;
    --floor_gb) floor_gb=$2; shift 2 ;;
    --max_jobs) max_jobs=$2; shift 2 ;;
    --max_age_hours) max_age_hours=$2; shift 2 ;;
    --area) area=$2; shift 2 ;;
    --sweep) sweep_list=$2; shift 2 ;;
    -h|--help) usage; exit 0 ;;
    --) shift; break ;;
    *) echo "cmig_local_tmp: ERROR: unknown option $1" >&2; exit 2 ;;
  esac
done

if [ -n "${SLURM_JOB_ID:-}" ]; then
  jobid=$SLURM_JOB_ID; area=${area:-/tmp}; floor_gb=${floor_gb:-100}
elif [ -n "${JOB_ID:-}" ]; then
  jobid=$JOB_ID; area=${area:-/scratch}; floor_gb=${floor_gb:-50}
else
  jobid=
fi
host=$(hostname -s)
user=$(id -un)
base=$area/cmig_$user/jobs

# ---------------------------------------------------------------------------
if [ -n "$sweep_list" ]; then
  if [ -z "$jobid" ]; then
    echo "cmig_local_tmp: ERROR: --sweep runs as a cluster job" >&2; exit 2
  fi
  if [ ! -f "$sweep_list" ]; then
    echo "cmig_local_tmp: ERROR: $sweep_list not found" >&2; exit 2
  fi
  echo "cmig_local_tmp: sweep of $base/${host}_* on $host"
  cutoff=$(( $(stat -c %Y "$sweep_list") - 3600 ))
  n=0
  if [ -d "$base" ]; then
    while IFS= read -r -d '' d; do
      id=${d##*/${host}_}
      grep -qx -- "$id" "$sweep_list" && continue
      kb=$(du -sk -- "$d" 2>/dev/null | cut -f1)
      if rm -rf -- "$d"; then
        echo "cmig_local_tmp: removed $d (${kb:-?} KB; job $id not in the queue)"
        n=$((n + 1))
      else
        echo "cmig_local_tmp: WARNING: failed to remove $d"
      fi
    done < <(find "$base" -mindepth 1 -maxdepth 1 -type d -name "${host}_*" \
               ! -newermt "@$cutoff" -print0)
  fi
  echo "cmig_local_tmp: sweep on $host: $n folders removed"
  exit 0
fi

# ---------------------------------------------------------------------------
if [ $# -eq 0 ]; then
  echo "cmig_local_tmp: ERROR: no command given" >&2; exit 2
fi
cmd=("$@")
folder=
reason=
free_gb=NA
n_jobs=NA
if [ -z "$jobid" ]; then
  reason="not a cluster job"
elif [ ! -d "$area" ] || [ ! -w "$area" ]; then
  reason="$area not found or not writable on $host"
else
  # leftovers of this host's jobs killed before their own cleanup
  if [ -d "$base" ]; then
    while IFS= read -r -d '' d; do
      if rm -rf -- "$d"; then
        echo "cmig_local_tmp: removed $d (older than $max_age_hours h)"
      else
        echo "cmig_local_tmp: WARNING: failed to remove $d"
      fi
    done < <(find "$base" -mindepth 1 -maxdepth 1 -type d -name "${host}_*" \
               -mmin +$((max_age_hours * 60)) -print0)
    n_jobs=$(find "$base" -mindepth 1 -maxdepth 1 -type d -name "${host}_*" | wc -l)
  else
    n_jobs=0
  fi
  free_gb=$(df -P -k "$area" | awk 'NR == 2 {printf "%d", $4 / 1048576}')
  if [ -z "$free_gb" ]; then
    reason="df failed on $area"
  elif [ $((free_gb - need_gb)) -lt "$floor_gb" ]; then
    reason="$free_gb GB free on $area, less than $need_gb GB + the $floor_gb GB floor"
  elif [ "$n_jobs" -ge "$max_jobs" ]; then
    reason="$n_jobs local-tmp jobs on $host, the cap is $max_jobs"
  elif ! mkdir -p "$base/${host}_$jobid"; then
    reason="mkdir $base/${host}_$jobid failed"
  else
    folder=$base/${host}_$jobid
  fi
fi

if [ -z "$folder" ]; then
  echo "cmig_local_tmp: NFS tmp: $reason"
  exec "${cmd[@]}"
fi

echo "cmig_local_tmp: local tmp $folder ($free_gb GB free on $area," \
     "$n_jobs other local-tmp jobs on $host)"
case "${cmd[0]##*/}" in
  singularity|apptainer)
    if [ "${cmd[1]}" = exec ] && [ "$area" != /tmp ]; then
      cmd=("${cmd[0]}" exec -B "$area" "${cmd[@]:2}")
    fi
    ;;
esac
cmd+=("--$tmp_arg" "$folder")

child=
cleanup() {
  if [ -n "$folder" ] && [ -d "$folder" ]; then
    if rm -rf -- "$folder"; then
      echo "cmig_local_tmp: removed $folder"
    else
      echo "cmig_local_tmp: WARNING: failed to remove $folder"
    fi
  fi
  folder=
}
on_signal() {
  echo "cmig_local_tmp: caught SIG$1"
  if [ -n "$child" ]; then
    kill -TERM "$child" 2>/dev/null
    wait "$child" 2>/dev/null
  fi
  cleanup
  exit $((128 + $2))
}
trap 'on_signal TERM 15' TERM
trap 'on_signal INT 2' INT
trap 'on_signal HUP 1' HUP
trap cleanup EXIT

# in the background, so a signal is handled while it runs
"${cmd[@]}" &
child=$!
wait "$child"
rc=$?
child=
cleanup
exit $rc
