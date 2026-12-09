ExternalReadMe.txt

This directory is the location to clone the Fireweed and Burnup code libraries. Run scripts/get_external.sh from the repo root:
it clones them at the pinned hashes and applies the local fixes in scripts/external_patches/<Module>/*.patch
(Fireweed 0001: the all-zero fuel check took loadings as int, so process fire never ignited on fuel beds < 1 kg m-2).
Re-run the script on an existing clone to pick up new patches.
