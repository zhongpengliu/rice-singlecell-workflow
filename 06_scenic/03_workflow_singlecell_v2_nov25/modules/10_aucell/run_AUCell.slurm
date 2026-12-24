#!/bin/bash
# Disabled legacy entrypoint: copied v1 launchers must never run outside transaction guard.
echo "V2: use root run_stage.slurm with an explicit stage; see README.md" >&2
exit 64
