# Retire codec scratch recovery

The retained-format converters that wrote `.rnaa_codec_scratch` appeared only
in development builds. RNAA 0.4 removes startup recovery for those writers,
including the old journal reader and automatic directory relocation. Removing
that path eliminates recovery code and a project-opening filesystem mutation.

Affected users can stop the development build and inspect or remove its scratch
directory manually. Existing journals and payloads stay where the old writer
left them. Storage usage reports them as unindexed project files.
[Codec scratch cleanup](../codec-scratch-cleanup.md)
