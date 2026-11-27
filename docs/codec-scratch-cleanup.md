# Codec scratch cleanup

Retired development builds of RNAA wrote temporary conversion output under
`.rnaa_codec_scratch/`. Existing temporary outputs and journals stay in place
when RNAA opens the project. If you used a development converter, stop that
build before inspecting or manually removing its scratch directory.

`rnaa storage usage --details` reports those files as unindexed project
storage. The download active-size limit covers current managed roots.
