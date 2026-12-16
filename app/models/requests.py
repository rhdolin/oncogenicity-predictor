from typing import Literal

from pydantic import BaseModel, ConfigDict, Field

from app.models.tumor_types import TumorType


GenomeBuild = Literal["GRCh37", "GRCh38"]

VCF_ROW_COLUMNS = (
    "Exactly these 8 VCF columns, in this order, separated by tabs or spaces:\n\n"
    "1. `CHROM`: 1-22, X or Y, with or without `chr` (chrM is not supported)\n"
    "2. `POS`\n"
    "3. `ID` (not used by the rules; echoed back with the row)\n"
    "4. `REF`\n"
    "5. `ALT`: `<DEL>`, `<DUP>`, `<DUP:TANDEM>`, `<INS>`, `<INV>`, `<CNV>`, or, for an insertion, the "
    "`REF` base followed by the inserted bases (breakends are not supported)\n"
    "6. `QUAL` (not used)\n"
    "7. `FILTER` (not used)\n"
    "8. `INFO`: `SVTYPE` (required); `END` (required for DEL, DUP, INV, CNV); `CN` (required for CNV); "
    "optional `SVLEN` (insertion length), `CIPOS`, `CIEND` (breakpoint confidence intervals); "
    "other INFO fields are ignored\n\n"
    "Paste the row unchanged from the VCF. FORMAT and sample columns are refused."
)


class BatchRequest(BaseModel):
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "variants": [
                    "NM_001002295.2:c.3G>A",
                    "NC_000023.11:g.32389644G>A",
                    "NC_000013.11:28027221:A:C",
                ],
                "tumorType": "Non-Small Cell Lung Cancer",
            }
        }
    )

    variants: list[str] = Field(
        min_length=1,
        description=(
            "List of variants to normalize. Each variant must be in "
            "HGVS or SPDI format on an NC_ or NM_ reference sequence."
        ),
    )
    tumorType: TumorType | None = Field(
        default=None,
        description="Optional tumor type used for context-dependent evidence rules.",
    )


class SVBatchRequest(BaseModel):
    model_config = ConfigDict(
        json_schema_extra={
            "example": {
                "build": "GRCh38",
                "tumorType": "Colorectal Cancer",
                "vcf": [
                    "chr17 39680000 . G <CNV> . PASS SVTYPE=CNV;END=39740000;CN=8",
                    "chr5 112700000 . T <DEL> . PASS SVTYPE=DEL;END=112850000;CN=0",
                ],
            }
        }
    )

    build: GenomeBuild = Field(description="Genome build of the VCF rows.")
    tumorType: TumorType | None = Field(
        default=None,
        description="Optional tumor type; needed for the amplification rule.",
    )
    vcf: list[str] = Field(
        min_length=1,
        description="VCF rows, one per SV. " + VCF_ROW_COLUMNS,
    )
