# Proving ground — free-inner-rank

diag(x,y) and [[x,1],[1,y]] decided rank 2; rank-1 factorisation verified, tamper rejected; commutator invisible to scalar eval, seen at k=2.

Cross-architecture: `cargo test` + `cargo run --example demo` run on
ProArt (x86_64) and Thor (aarch64); demo prints `proving_checksum()`
which must match bit-for-bit. Recorded in lane-E report 2026-12-27.
