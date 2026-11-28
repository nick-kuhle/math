# tasks/

`open.txt` — JSONL work units, one per line:
`{"id", "k", "dlo", "dhi", "rlo", "rhi"}` — a contiguous rectangle of the (d,z)
plane. Disjoint by construction (`make_tasks.py` partitions the V1 region).

Completed units are recorded in `results/done.txt` (task id, node id, timestamp);
their manifests land in `results/` and define the certified coverage frontier.

Nodes select tasks by rendezvous hashing on their node id — no claiming needed;
occasional two-node collisions are accepted and act as free replication.

Coordinator duties: extend `open.txt` as regions are consumed, verify submitted
hits centrally, re-run a random sample of tasks for fault detection, and publish
coverage statistics.
