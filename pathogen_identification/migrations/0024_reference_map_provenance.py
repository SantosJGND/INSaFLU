import django.db.models.deletion
from django.db import migrations, models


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
    ]
