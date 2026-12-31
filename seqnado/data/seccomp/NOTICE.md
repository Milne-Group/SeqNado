# Docker seccomp profile for the SeqNado launcher

`launcher.json` is derived from Docker's default seccomp profile.

- Source: https://github.com/moby/profiles, file `seccomp/default.json`
- Commit: `9ee3204f0d0cfa19ca2c6a7b0fcf5a2b353954ae` (blob `9c0fcd1c2ab524e1044af172b003b8b5563388f5`)
- Licence: Apache-2.0, see `LICENSE` in this directory

Modification by SeqNado: one rule appended to `syscalls`, allowing `mount`,
`setns`, `umount2` and `unshare`. Apptainer needs them to run images as an
unprivileged user. Nothing else differs from the upstream file.

Each of the four was found to be necessary on linux/arm64 with Apptainer 1.6.1
(Docker Desktop, kernel 7.0.14-linuxkit): without it, running a rule container
fails. `clone`, `clone3`, `pivot_root` and `umount` are not needed: Apptainer
falls back to move and chroot without `pivot_root`, and `umount` only exists on
32-bit x86. The list has not been verified on amd64.

To update, take the new upstream file, append the same rule and record the new
commit here.
