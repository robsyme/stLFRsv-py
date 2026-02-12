"""VCF output for SV events."""
from __future__ import annotations
import io
from datetime import date
from stlfrsv.models import SVEvent

_VCF_HEADER = """##fileformat=VCFv4.2
##fileDate={date}
##source=stLFRsv
##ALT=<ID=DEL,Description="Deletion">
##ALT=<ID=DUP,Description="Duplication">
##ALT=<ID=INV,Description="Inversion">
##INFO=<ID=SVTYPE,Number=1,Type=String,Description="Type of structural variant">
##INFO=<ID=END,Number=1,Type=Integer,Description="End position of the variant">
##INFO=<ID=SVLEN,Number=1,Type=Integer,Description="Length of the variant">
##INFO=<ID=CHR2,Number=1,Type=String,Description="Mate chromosome for BND">
##INFO=<ID=POS2,Number=1,Type=Integer,Description="Mate position for BND">
##INFO=<ID=SHARED_BC,Number=1,Type=Integer,Description="Number of shared barcodes">
##INFO=<ID=NLINKS,Number=1,Type=Integer,Description="Number of supporting links">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"""


def write_vcf(events: list[SVEvent], output: io.TextIOBase) -> None:
    """Write SV events as VCF 4.2 records.

    Intra-chromosomal SVs (DEL, DUP, INV) use standard <TYPE> ALT notation
    with END and SVLEN. Translocations use BND breakend notation. Each
    record includes SHARED_BC and NLINKS INFO fields.
    """
    output.write(_VCF_HEADER.format(date=date.today().strftime("%Y%m%d")))
    output.write("\n")
    for event in events:
        link = event.primary_link
        chrom, pos = event.chrom_a, event.pos_a
        sv_type = event.sv_type
        quality = f"{event.quality:.0f}"
        filt = event.filter_status if event.filter_status != "." else "."
        info_parts = []
        if sv_type == "TRA":
            info_parts.append("SVTYPE=BND")
            info_parts.append(f"CHR2={event.chrom_b}")
            info_parts.append(f"POS2={event.pos_b}")
            alt = f"N[{event.chrom_b}:{event.pos_b}["
        else:
            info_parts.append(f"SVTYPE={sv_type}")
            info_parts.append(f"END={event.pos_b}")
            svlen = event.pos_b - event.pos_a
            if sv_type == "DEL":
                svlen = -svlen
            info_parts.append(f"SVLEN={svlen}")
            alt = f"<{sv_type}>"
        info_parts.append(f"SHARED_BC={link.shared_barcodes}")
        info_parts.append(f"NLINKS={len(event.links)}")
        output.write(f"{chrom}\t{pos}\t{event.event_id}\tN\t{alt}\t{quality}\t{filt}\t{';'.join(info_parts)}\n")
