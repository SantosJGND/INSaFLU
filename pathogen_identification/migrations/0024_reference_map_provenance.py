import django.db.models.deletion
from django.db import migrations, models


def _simplify_accid(accid):
    if accid is None:
        return None

    chars_to_replace = [
        ".",
        ";",
        ":",
        "|",
        "/",
        " ",
        "[",
        "]",
        "-",
        "(",
        ")",
        ",",
        "^",
        "~",
    ]
    for char in chars_to_replace:
        accid = accid.replace(char, "_")
    return accid


def backfill_reference_map_provenance(apps, schema_editor):
    RawReference = apps.get_model("pathogen_identification", "RawReference")
    ReferenceMap_Main = apps.get_model("pathogen_identification", "ReferenceMap_Main")
    ReferenceSourceFileMap = apps.get_model(
        "pathogen_identification", "ReferenceSourceFileMap"
    )

    raw_reference_index = {}
    for raw_reference in RawReference.objects.all().iterator():
        key = (
            raw_reference.run_id,
            str(raw_reference.taxid) if raw_reference.taxid is not None else None,
            _simplify_accid(raw_reference.accid),
        )
        raw_reference_index.setdefault(key, []).append(raw_reference.pk)

    for map_row in ReferenceMap_Main.objects.filter(
        raw_reference__isnull=True
    ).iterator():
        key = (
            map_row.run_id,
            str(map_row.taxid) if map_row.taxid is not None else None,
            map_row.reference,
        )
        matches = raw_reference_index.get(key, [])
        if len(matches) == 1:
            map_row.raw_reference_id = matches[0]
            map_row.save(update_fields=["raw_reference"])

    for map_row in ReferenceMap_Main.objects.filter(
        raw_reference__isnull=False,
        reference_source_map__isnull=True,
    ).select_related("raw_reference").iterator():
        raw_reference = map_row.raw_reference
        if raw_reference.taxid is None or raw_reference.accid is None:
            continue

        candidates = ReferenceSourceFileMap.objects.filter(
            reference_source_file__isnull=False,
            reference_source__taxid__taxid=str(raw_reference.taxid),
            reference_source__accid=raw_reference.accid,
        )
        system_candidates = list(
            candidates.filter(
                reference_source_file__owner__isnull=True
            ).values_list("pk", flat=True)[:2]
        )
        if len(system_candidates) == 1:
            map_row.reference_source_map_id = system_candidates[0]
            map_row.save(update_fields=["reference_source_map"])
            continue
        if len(system_candidates) > 1:
            continue

        all_candidates = list(candidates.values_list("pk", flat=True)[:2])
        if len(all_candidates) == 1:
            map_row.reference_source_map_id = all_candidates[0]
            map_row.save(update_fields=["reference_source_map"])


class Migration(migrations.Migration):

    dependencies = [
        ("pathogen_identification", "0023_metareference_source_reference_maps"),
    ]

    operations = [
        migrations.AddField(
            model_name="referencemap_main",
            name="raw_reference",
            field=models.ForeignKey(
                blank=True,
                null=True,
                on_delete=django.db.models.deletion.SET_NULL,
                related_name="reference_maps",
                to="pathogen_identification.rawreference",
            ),
        ),
        migrations.AddField(
            model_name="referencemap_main",
            name="reference_source_map",
            field=models.ForeignKey(
                blank=True,
                null=True,
                on_delete=django.db.models.deletion.SET_NULL,
                related_name="reference_maps",
                to="pathogen_identification.referencesourcefilemap",
            ),
        ),
        migrations.RunPython(
            backfill_reference_map_provenance,
            migrations.RunPython.noop,
        ),
    ]
