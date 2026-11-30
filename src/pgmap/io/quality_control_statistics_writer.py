import argparse
import json
from importlib.metadata import version

from pgmap.model.quality_control_statistics import QualityControlStatistics


def write_quality_control_statistics(cli_args: argparse.Namespace, qc_stats: QualityControlStatistics, include_barcode_statistics=True):
    with open(cli_args.quality_control, 'w') as f:
        cli_args_dict = vars(cli_args)

        qc_stats_dict = qc_stats._asdict()

        if not include_barcode_statistics:
            del cli_args_dict["barcodes"]
            del cli_args_dict["barcode_error"]
            del cli_args_dict["barcode_revcomp"]
            cli_args_dict["trim_strategy"] = cli_args_dict["trim_strategy"][:2]

            del qc_stats_dict["barcode_mismatch_rate"]
            del qc_stats_dict["barcode_distance_mean"]
            del qc_stats_dict["barcode_distance_variance"]

        qc_report = {"input": cli_args_dict, "version": version("pgmap")}
        qc_report.update(qc_stats_dict)


        json.dump(qc_report, f, indent=4)
