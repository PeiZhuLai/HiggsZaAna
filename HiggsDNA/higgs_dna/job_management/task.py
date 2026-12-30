"""
Much of the code is taken from:
    ProjectMetis metis/Task.py: https://github.com/aminnj/ProjectMetis/blob/f9e71556cb84496731fa71dcab2dfc82b6e3022f/metis/Task.py
    Author: Nick Amin
"""
import copy
import os
import math
import json
import sys
import time
from tqdm import tqdm
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
from awkward._connect.pyarrow.table_conv import (
    awkward_arrow_field_to_native,
    convert_awkward_arrow_table_to_native,
)

import logging
# logger = logging.getLogger(__name__)
from higgs_dna.utils.logger_utils import simple_logger
logger = simple_logger(__name__)

from higgs_dna.job_management.jobs import Job 
from higgs_dna.utils.misc_utils import create_chunks
from higgs_dna.utils.progress_bar import ProgressBar
from higgs_dna.constants import CENTRAL_WEIGHT


def _replace_or_add_column(table, name, column):
    column_idx = table.schema.get_field_index(name)
    if column_idx >= 0:
        return table.set_column(column_idx, name, column)
    return table.append_column(name, column)


def _replace_or_add_field(schema, field):
    field_idx = schema.get_field_index(field.name)
    if field_idx >= 0:
        return schema.set(field_idx, field)
    return schema.append(field)


def _normalize_arrow_field(field):
    native_field = awkward_arrow_field_to_native(field)
    if isinstance(native_field.type, pa.BaseExtensionType):
        native_field = pa.field(
            native_field.name,
            native_field.type.storage_type,
            nullable=native_field.nullable,
        )
    return native_field


def _normalize_arrow_schema(schema):
    return pa.schema(
        [_normalize_arrow_field(field) for field in schema],
        metadata=schema.metadata,
    )


def _normalize_arrow_table(table):
    if any(isinstance(field.type, pa.BaseExtensionType) for field in table.schema):
        table = convert_awkward_arrow_table_to_native(table)
    return table


def _get_parquet_read_retry_attempts():
    try:
        return max(1, int(os.environ.get("HIGGSDNA_PARQUET_READ_RETRIES", "6")))
    except ValueError:
        return 6


def _get_parquet_read_retry_delay():
    try:
        return max(0.0, float(os.environ.get("HIGGSDNA_PARQUET_READ_RETRY_DELAY", "10")))
    except ValueError:
        return 10.0


def _with_parquet_io_retries(operation, path, description):
    attempts = _get_parquet_read_retry_attempts()
    delay = _get_parquet_read_retry_delay()
    last_error = None

    for attempt_idx in range(1, attempts + 1):
        try:
            return operation(attempt_idx)
        except OSError as exc:
            last_error = exc
            if attempt_idx >= attempts:
                break
            logger.warning(
                "[Parquet] Error while reading %s from '%s': %s. Retrying in %.1f seconds (%d/%d).",
                description,
                path,
                exc,
                delay,
                attempt_idx,
                attempts,
            )
            time.sleep(delay)

    raise last_error


def _open_parquet_file(path):
    return _with_parquet_io_retries(
        lambda attempt_idx: pq.ParquetFile(path),
        path,
        "parquet metadata",
    )


def _read_parquet_row_group(path, row_group_idx, parquet_file=None):
    active_parquet_file = parquet_file

    def read(attempt_idx):
        nonlocal active_parquet_file
        if attempt_idx > 1 or active_parquet_file is None:
            active_parquet_file = pq.ParquetFile(path)
        return _normalize_arrow_table(active_parquet_file.read_row_group(row_group_idx))

    return _with_parquet_io_retries(
        read,
        path,
        "row group %d" % row_group_idx,
    )


def _get_parquet_schema_arrow(path):
    return _open_parquet_file(path).schema_arrow


def _iter_parquet_row_groups(path):
    parquet_file = _open_parquet_file(path)
    for row_group_idx in range(parquet_file.num_row_groups):
        yield _read_parquet_row_group(path, row_group_idx, parquet_file)


def _default_column_for_missing_field(field, length):
    """
    Fill missing scalar numeric/boolean branches with a neutral value to preserve the
    pre-streaming merge behavior, and fall back to typed nulls for everything else.
    """
    if pa.types.is_boolean(field.type):
        return pa.array([True] * length, type=field.type)
    if pa.types.is_integer(field.type):
        return pa.array([1] * length, type=field.type)
    if pa.types.is_floating(field.type):
        return pa.array([1.0] * length, type=field.type)
    return pa.nulls(length, type=field.type)


def _is_weight_like_field(field_name):
    return field_name.startswith("weight_") or field_name == CENTRAL_WEIGHT + "_no_lumi"


def _normalize_schema_for_merge(schema, is_data):
    schema = _normalize_arrow_schema(schema)
    if is_data:
        return schema

    normalized_schema = schema
    for field in schema:
        if _is_weight_like_field(field.name):
            normalized_schema = _replace_or_add_field(
                normalized_schema,
                pa.field(field.name, pa.float64()),
            )
    return normalized_schema


def _schema_conflict_details(paths, schemas):
    field_types = {}
    for path, schema in zip(paths, schemas):
        for field in schema:
            field_types.setdefault(field.name, {})
            field_types[field.name].setdefault(str(field.type), [])
            field_types[field.name][str(field.type)].append(path)

    details = []
    for name, types in field_types.items():
        if len(types) <= 1:
            continue
        formatted_types = []
        for type_name, type_paths in types.items():
            basenames = [os.path.basename(path) for path in type_paths[:2]]
            suffix = "" if len(type_paths) <= 2 else ", ..."
            formatted_types.append("%s in %s%s" % (type_name, ", ".join(basenames), suffix))
        details.append("%s -> %s" % (name, "; ".join(formatted_types)))

    if not details:
        return ""

    return " Conflicting fields: %s." % (" | ".join(details[:5]))


def _get_merged_output_schema(paths, is_data, task_name, syst_tag):
    schemas = [
        _normalize_schema_for_merge(_get_parquet_schema_arrow(path), is_data)
        for path in paths
    ]
    try:
        merged_schema = pa.unify_schemas(schemas)
    except (pa.ArrowInvalid, pa.ArrowTypeError) as exc:
        raise RuntimeError(
            "Schema mismatch while merging task '%s' syst '%s': could not unify parquet schemas.%s"
            % (task_name, syst_tag, _schema_conflict_details(paths, schemas))
        ) from exc

    if not is_data:
        merged_schema = _replace_or_add_field(
            merged_schema,
            pa.field(CENTRAL_WEIGHT, pa.float64()),
        )
        merged_schema = _replace_or_add_field(
            merged_schema,
            pa.field(CENTRAL_WEIGHT + "_no_lumi", pa.float64()),
        )

    return merged_schema


def _get_unified_parquet_schema(paths, task_name, syst_tag):
    schemas = [
        _normalize_arrow_schema(_get_parquet_schema_arrow(path))
        for path in paths
    ]
    try:
        return pa.unify_schemas(schemas)
    except (pa.ArrowInvalid, pa.ArrowTypeError) as exc:
        raise RuntimeError(
            "Schema mismatch while merging task '%s' syst '%s': could not unify parquet schemas.%s"
            % (task_name, syst_tag, _schema_conflict_details(paths, schemas))
        ) from exc


def _normalize_table_to_schema(table, target_schema, task_name, syst_tag, output_path):
    arrays = []
    for field in target_schema:
        column_idx = table.schema.get_field_index(field.name)
        if column_idx < 0:
            logger.warning(
                "[Task : merge_outputs] Task '%s' : output '%s' is missing field '%s' for syst '%s'. Filling with default values.",
                task_name,
                output_path,
                field.name,
                syst_tag,
            )
            arrays.append(_default_column_for_missing_field(field, len(table)))
            continue

        column = table.column(column_idx)
        if not column.type.equals(field.type):
            try:
                column = pc.cast(column, field.type)
            except (pa.ArrowInvalid, pa.ArrowTypeError) as exc:
                raise RuntimeError(
                    "Schema mismatch while merging task '%s' syst '%s': field '%s' in '%s' has type '%s', expected '%s'."
                    % (task_name, syst_tag, field.name, output_path, column.type, field.type)
                ) from exc
        arrays.append(column)

    return pa.Table.from_arrays(arrays, schema=target_schema)


def _constant_column(value, length, field_type):
    return pa.array([value] * length, type=field_type)


def _rewrite_parquet_with_constant_column(path, field, value, task_name, syst_tag):
    parquet_file = _open_parquet_file(path)
    schema = _normalize_arrow_schema(parquet_file.schema_arrow)
    if schema.get_field_index(field.name) >= 0:
        return False

    target_schema = _replace_or_add_field(schema, field)
    tmp_path = path + ".tmp"
    if os.path.exists(tmp_path):
        os.remove(tmp_path)

    writer = None
    try:
        for row_group_idx in range(parquet_file.num_row_groups):
            table = _read_parquet_row_group(path, row_group_idx, parquet_file)
            table = _replace_or_add_column(
                table,
                field.name,
                _constant_column(value, len(table), field.type),
            )
            table = _normalize_table_to_schema(
                table,
                target_schema,
                task_name,
                syst_tag,
                path,
            )

            if writer is None:
                writer = pq.ParquetWriter(tmp_path, target_schema)
            writer.write_table(table)

        if writer is None:
            writer = pq.ParquetWriter(tmp_path, target_schema)
    finally:
        if writer is not None:
            writer.close()

    os.replace(tmp_path, path)
    return True


class Task():
    """
    A ``Task`` splits input files for a given sample x year among jobs and performs the monitoring, bookkeeping, and post-processing. 
    It shares management of ``Job`` activity with the ``JobsManager`` class, which configures the jobs for local/condor submission and handles the actual submission.

    :param name: name to identify this Task
    :type name: str
    :param output_dir: base directory for this Task. Each ``Job`` will have its own subdirectory within.
    :type output_dir: str
    :param files: list of input files for this sample x year
    :type files: list
    :param config: dictionary that specifies the physics content (samples, tag sequence, systematics) of this Task and its subsequent ``Job``s
    :type config: dict
    """
    def __init__(self, name, output_dir, files, config, **kwargs):
        self.name = name
        self.output_dir = os.path.abspath(output_dir)
        self.files = files
        self.config = config
        self.job_config = copy.deepcopy(config)
        self.job_config["sample"]["files"] = None # lightweight config to send to jobs

        self.min_completion_frac = kwargs.get("min_completion_frac", 1.0)
        self.fpo = kwargs.get("fpo", None) # number of input files per job
        self.max_jobs = kwargs.get("max_jobs", None) 

        for key, val in kwargs.items():
            setattr(self, key, val)

        if self.max_jobs is None:
            self.max_jobs = -1

        if self.fpo is None:
            if hasattr(config["sample"], "fpo"):
                self.fpo = config["sample"].fpo
            elif isinstance(config["sample"], dict):
                if "fpo" in config["sample"].keys():
                    self.fpo = config["sample"]["fpo"]
        if self.fpo is None:
            self.fpo = 1
  

        os.system("mkdir -p %s" % self.output_dir)

        self.complete = False
        self.merged_output_files = False
        self.wrote_process_ids = False
        self.wrote_years = False
        self.pbar = ProgressBar(self.name)

        self.phys_summary = {
                "n_events_initial" : 0,
                "n_events_selected" : {},
                "sum_weights" : 0.0,
        }

        self.performance = {
                "time" : 0.0,
                "time_load" : 0.0,
                "time_syst" : 0.0,
                "time_taggers" : 0.0
        }
 

        self.jobs = []
        self.create_jobs()

        self.summary = {}
        self.outputs = {}
        self.merged_outputs = {}
        self.summarize()
        

    def create_jobs(self):
        """
        Split input files across jobs per the specified number of files per job (``fpo``) and create virtual ``Job`` instances.
        """
        logger.info("[Task: create_jobs] Task '%s' : splitting %d input files into %d jobs" % (self.name, len(self.files), math.ceil(float(len(self.files)) / float(self.fpo)))) 
        file_splits = create_chunks(self.files, self.fpo)
        file_splits = file_splits
        # Pei-Zhu
        # for idx, file_split in enumerate(tqdm(file_splits)):
        for idx, file_split in enumerate(tqdm(
            file_splits,
            dynamic_ncols=True,
            ascii=True,
            disable=not sys.stdout.isatty()
        )):
            if self.max_jobs >= 0:
                if idx >= self.max_jobs:
                    continue

            # Check if this job was already previously added (may happen if user runs with --short and then removes it)
            if idx < len(self.jobs):
                continue

            self.jobs.append(
                    Job(
                        name = self.name,
                        function = copy.deepcopy(self.config["function"]),
                        inputs = file_split,
                        dir = self.output_dir,
                        idx = idx + 1,
                        config = copy.deepcopy(self.job_config)
                    )
            )

            self.complete = False # if we just added a new job, not complete yet (had to add this for when running once with --short and then rerunning without it)
            self.merged_output_files = False


    def process(self, job_map = None):
        """
        Monitor job progress and perform post-processing when complete.
        
        :param job_map: a dictionary mapping jobs to their process/cluster ids, provided by the JobsManager
        :type job_map: dict
        """
        if self.complete:
            if self.merged_output_files:
                for syst_tag, output in self.merged_outputs.items():
                    if not os.path.exists(output):
                        logger.warning("[Task : process] A file may have been deleted. Task '%s' was marked as complete, but output '%s' is not present." % (self.name, output))
            return

        # Check status of all jobs
        for job in self.jobs:
            if job_map is not None:
                if os.path.exists(job.summary_file):
                    job.status = "completed"
                elif job.cluster_id in job_map.keys():
                    if job_map[job.cluster_id] is not None:
                        job.status = job_map[job.cluster_id]
                        # condor JobStatus 4 means the process exited, not that it
                        # succeeded: a job that exits 1 is briefly listed as 4 before
                        # leaving the queue. Without a summary it failed; calling it
                        # "completed" sends the summary reader below into an endless
                        # retry loop on a file that will never appear.
                        if job.status == "completed":
                            job.status = "failed"
                        continue
                elif job.status == "retired":
                    continue
                else:
                    job.status = "failed"
            else:
                job.query_status()

        # Are we done?
        self.n_completed_jobs = len([job for job in self.jobs if job.status == "completed"]) 
        self.n_retired_jobs = len([job for job in self.jobs if job.status == "retired"]) 
        self.completion_frac = float(self.n_completed_jobs) / float(len(self.jobs))
        self.completion_or_retired_frac = float(self.n_completed_jobs + self.n_retired_jobs) / float(len(self.jobs))

        # Did we successfully process minimum fraction of completed jobs?
        if self.completion_frac >= self.min_completion_frac:
            logger.info("[Task : process] Task '%s' COMPLETED : %d/%d (%.2f percent) of jobs completed, which is >= the minimum job completion fraction for this task (%.2f percent)." % (self.name, self.n_completed_jobs, len(self.jobs), 100. * self.completion_frac, 100. * self.min_completion_frac))
            self.complete = True # Done

        # Otherwise, are the uncompleted jobs "retired" (meaning they failed up to the maximum number of retries)?
        # If so, we will mark this as done but give you a warning about the retired jobs.
        # You can resubmit these jobs with the option --unretire_jobs in run_analysis.py
        elif self.completion_or_retired_frac >= self.min_completion_frac:
            logger.info("[Task : process] Task '%s' COMPLETED : %d/%d (%.2f percent) of jobs completed/retired which is >= the minimum job completion fraction for this task (%.2f percent)." % (self.name, self.n_completed_jobs + self.n_retired_jobs, len(self.jobs), 100. * self.completion_or_retired_frac, 100. * self.min_completion_frac))
            retired_jobs = [job for job in self.jobs if job.status == "retired"]
            for job in retired_jobs:
                if getattr(job, "retirement_reason", None) == "forced":
                    logger.warning("[Task : process] WARNING: Task '%s' retired job '%s' by request after %d previous submission attempts. If this is an MC sample, this will just reduce your statistics. If this is a data job, you have processed less events than you intended!" % (self.name, job.name_full, job.n_attempts))
                elif job.n_attempts <= 0:
                    logger.warning("[Task : process] WARNING: Task '%s' had to retire job '%s' after it reached the retry limit. The previous attempt count was not preserved in the saved state. If this is an MC sample, this will just reduce your statistics. If this is a data job, you have processed less events than you intended!" % (self.name, job.name_full))
                else:
                    logger.warning("[Task : process] WARNING: Task '%s' had to retire job '%s' since it ran unsuccessfully for %d straight times. If this is an MC sample, this will just reduce your statistics. If this is a data job, you have processed less events than you intended!" % (self.name, job.name_full, job.n_attempts))
            self.complete = True

        # If neither of the first three, we are not done yet
        else:
            self.summarize()
            return
        logger.info("[Task : process] Task '%s' : %d/%d (%.2f percent) of jobs completed/retired, which is >= the minimum job completion fraction for this task (%.2f percent). Marking task as complete." % (self.name, self.n_completed_jobs + self.n_retired_jobs, len(self.jobs), 100. * self.completion_or_retired_frac, 100. * self.min_completion_frac))
        # Clean up: kill any idle or running jobs
        n_killed = 0
        jobs_to_kill = [job for job in self.jobs if (job.status == "idle" or job.status == "running")]
        for job in jobs_to_kill:
            logger.debug("[Task : process] Task '%s' : since Task is COMPLETED, we are killing job '%s' with status '%s'" % (self.name, job.name_full, job.status))
            job.kill()
            job.status = "retired"
        jobs_to_retire = [job for job in self.jobs if not job.status == "completed"]
        for job in jobs_to_retire:
            job.force_retirement = True
        if n_killed > 0:
            logger.info("[Task : process] Task '%s' : since Task is COMPLETED, we killed all idle and running jobs (%d jobs killed)" % (self.name, n_killed))
        self.complete = True
        self.summarize()
        return

    
    def unretire_jobs(self):
        """
        Jobs that fail 5 times in a row are permanently "retired" by HiggsDNA, meaning they will not be submitted again.
        For MC, retired jobs just amount to a loss in statistics, as the scale1fb will be calculated based on the sum of event weights for successful jobs.
        For Data, however, there is no such trick and the user may want to submit some data jobs more than 5 times.
        The ``--unretire_jobs`` flag can be given to ``scripts/run_analysis.py`` in order to unretire and resubmit all retired jobs.
        """
        retired_jobs = [job for job in self.jobs if job.status == "retired"]
        if len(retired_jobs) == 0:
            return False

        logger.info("[Task : unretire_jobs] Task '%s' : since you are re-running with option --unretire_jobs, we are resubmitting %d jobs which were previously retired (meaning they repeatedly failed up to the number of max attempts)." % (self.name, len(retired_jobs)))
        for job in retired_jobs:
            logger.debug("[Task : unretire_jobs] Task '%s' : resubmitting job '%s' with status '%s' and %d previously failed attempts." % (self.name, job.name_full, job.status, job.n_attempts))
            job.n_attempts = 0
            job.force_retirement = False
            job.retirement_reason = None
            job.status = "waiting"
    
        self.complete = False
        self.merged_output_files = False
        self.wrote_years = False
        self.wrote_process_ids = False
        self.min_completion_frac = 1.0
        return True

    
    def retire_jobs(self):
        """
        All jobs that are not already complete will be retired.
        This can be undone through the ``unretire_jobs`` method.
        """
        self.process() 
        if self.n_completed_jobs > 0:
            logger.info("[Task : process] Task '%s' : `--retire_jobs` option was selected. %d/%d (%.2f percent) of jobs completed for this task and all others will be retired." % (self.name, self.n_completed_jobs, len(self.jobs), 100. * self.completion_frac)) 
            for job in self.jobs:
                job.force_retirement = True
            self.min_completion_frac = 0.000001

        else:
            logger.info("[Task : process] Task '%s' : `--retire_jobs` option was selected, but no jobs have completed yet for this task. Will set the minimum completion fraction to 0.000001, which will effectively retire all jobs once at least 1 finishes." % (self.name))
            self.min_completion_frac = 0.000001


    def summarize(self):
        """

        """
        # Summarize jobs
        job_summary = {}
        job_summary["all"] = len(self.jobs)
        for status in ["waiting", "idle", "running", "failed", "completed", "retired"]:
            job_summary[status] = len([job for job in self.jobs if job.status == status])
        self.summary["jobs"] = job_summary

        #if not self.complete:
        #    return

        completed_jobs = [job for job in self.jobs if job.status == "completed"]
        for job in completed_jobs:
            if job.processed: # don't record metadata twice
                continue

            # Try to open json summary file for the job
            # Wrapped in a try-except to avoid errors where the file exists but has not finished copying from the remote job
            copied = False
            while not copied:
                try:
                    with open(job.summary_file, "r") as f_in:
                        job_info = json.load(f_in)
                        copied = True
                except:
                    os.system("sleep 0.1s")
            self.phys_summary["n_events_initial"] += job_info["n_events"]
            if not self.config["sample"]["is_data"]:
                self.phys_summary["sum_weights"] += job_info["sum_weights"]
                if "sum_weights_mod25" in job_info:
                    total = self.phys_summary.get("sum_weights_mod25", [0.0] * 25)
                    self.phys_summary["sum_weights_mod25"] = [a + b for a, b in zip(total, job_info["sum_weights_mod25"])]

            for syst_tag, n_events in job_info["n_events_selected"].items():
                if syst_tag not in self.phys_summary["n_events_selected"].keys():
                    self.phys_summary["n_events_selected"][syst_tag] = n_events
                else:
                    self.phys_summary["n_events_selected"][syst_tag] += n_events

            for syst_tag, output in job_info["outputs"].items():
                if syst_tag not in self.outputs.keys():
                    self.outputs[syst_tag] = []
                # Check the number of events
                if job_info["n_events_selected"].get(syst_tag, 0) == 0:
                    continue
                # Check whether the file exists
                if not os.path.exists(output):
                    logger.error(
                        "[Task : summarize] Missing output for job '%s' syst '%s': %s",
                        job.name, syst_tag, output
                    )
                    # job.status = "failed"
                    continue
                # Only when nEvents > 0 & file exists, we append 
                self.outputs[syst_tag].append(output)

            self.performance["time"] += job_info["time"]
            for portion in ["load", "syst", "taggers"]:
                self.performance["time_%s" % portion] += float(job_info["time"]) * job_info["time_frac_%s" % portion]

            job.processed = True # make sure we don't record its metadata again


        if not self.config["sample"]["is_data"]:
            self.phys_summary["norm_factor"] = self.config["sample"]["norm_factor"]
            if self.phys_summary["sum_weights"] > 0.:
                self.phys_summary["scale1fb"] = (self.config["sample"]["norm_factor"] * 1000.) / self.phys_summary["sum_weights"]
            else:
                self.phys_summary["scale1fb"] = 0.
            self.lumi = self.config["sample"]["lumi"]
            self.scale1fb = self.phys_summary["scale1fb"]
        self.summary["physics"] = self.phys_summary
        self.summary["performance"] = self.performance
        self.pbar.update(job_summary, self.performance, self.phys_summary)


    def merge_outputs(self):
        """
        Merge output files from all completed jobs into a single file per systematic with independent collection.
        If MC, we also scale the central weight by scale1fb and luminosity, where scale1fb is calculated
        from the sum of weights of completed jobs. We also add a branch CENTRAL_WEIGHT + "_no_lumi" which has just
        scale1fb applied and is not scaled by luminosity.
        """
        self.merged_outputs = {}
        for syst_tag, outputs in self.outputs.items():
            if not outputs:
                continue
            
            merged_output = self.output_dir + "/merged_%s.parquet" % (syst_tag)
            self.merged_outputs[syst_tag] = merged_output
            if os.path.exists(merged_output) and not getattr(self, "remerge", False):
                logger.info(
                    "[Task : merge_outputs] Task '%s' : merged output '%s' already exists for syst '%s', skipping.",
                    self.name,
                    merged_output,
                    syst_tag,
                )
                continue
            elif os.path.exists(merged_output) and getattr(self, "remerge", False):
                logger.info(
                    "[Task : merge_outputs] Task '%s' : merged output '%s' already exists for syst '%s', but remerge is enabled so it will be overwritten.",
                    self.name,
                    merged_output,
                    syst_tag,
                )
            merged_schema = _get_merged_output_schema(
                outputs,
                self.config["sample"]["is_data"],
                self.name,
                syst_tag,
            )
            process_id = self.config["sample"].get("process_id")
            year = self.config["sample"].get("year")
            if process_id is not None:
                merged_schema = _replace_or_add_field(
                    merged_schema,
                    pa.field("process_id", pa.float64()),
                )
            if year is not None:
                merged_schema = _replace_or_add_field(
                    merged_schema,
                    pa.field("year", pa.string()),
                )
            logger.info(
                "[Task : merge_outputs] Task '%s' : streaming merge of %d parquet files into '%s'.",
                self.name,
                len(outputs),
                merged_output,
            )

            if os.path.exists(merged_output):
                os.remove(merged_output)

            writer = None
            writer_schema = None
            try:
                for output_idx, output in enumerate(outputs, start=1):
                    if output_idx == 1 or output_idx == len(outputs) or output_idx % 25 == 0:
                        logger.info(
                            "[Task : merge_outputs] Task '%s' : processing parquet %d/%d for syst '%s'.",
                            self.name,
                            output_idx,
                            len(outputs),
                            syst_tag,
                        )

                    for table in _iter_parquet_row_groups(output):
                        if not self.config["sample"]["is_data"]:
                            logger.debug(
                                "[Task : merge_outputs] Task '%s' : scaling central weight branch '%s' for syst '%s' by scale1fb (%.13f) times lumi (%.2f).",
                                self.name,
                                CENTRAL_WEIGHT,
                                syst_tag,
                                self.scale1fb,
                                self.lumi,
                            )
                            central_weight = pc.cast(table.column(CENTRAL_WEIGHT), pa.float64())
                            central_weight_scaled = pc.multiply(
                                central_weight,
                                pa.scalar(self.scale1fb * self.lumi, type=pa.float64()),
                            )
                            central_weight_no_lumi = pc.multiply(
                                central_weight,
                                pa.scalar(self.scale1fb, type=pa.float64()),
                            )
                            table = _replace_or_add_column(table, CENTRAL_WEIGHT, central_weight_scaled)
                            table = _replace_or_add_column(
                                table,
                                CENTRAL_WEIGHT + "_no_lumi",
                                central_weight_no_lumi,
                            )

                        if process_id is not None:
                            table = _replace_or_add_column(
                                table,
                                "process_id",
                                _constant_column(float(process_id), len(table), pa.float64()),
                            )
                        if year is not None:
                            table = _replace_or_add_column(
                                table,
                                "year",
                                _constant_column(str(year), len(table), pa.string()),
                            )

                        table = _normalize_table_to_schema(
                            table,
                            merged_schema,
                            self.name,
                            syst_tag,
                            output,
                        )

                        if writer is None:
                            writer_schema = merged_schema
                            writer = pq.ParquetWriter(merged_output, writer_schema)
                        elif not table.schema.equals(writer_schema):
                            raise RuntimeError(
                                "Schema mismatch while merging task '%s' syst '%s': normalized schema for '%s' still does not match the merge schema."
                                % (self.name, syst_tag, output)
                            )

                        writer.write_table(table)
            finally:
                if writer is not None:
                    logger.info(
                        "[Task : merge_outputs] Task '%s' : closing merged parquet for syst '%s'.",
                        self.name,
                        syst_tag,
                    )
                    writer.close()
                    logger.info(
                        "[Task : merge_outputs] Task '%s' : finished merged parquet for syst '%s'.",
                        self.name,
                        syst_tag,
                    )

        self.wrote_process_ids = False
        self.wrote_years = False
        self.merged_output_files = True


    def add_process_id(self):
        """
        Add a field "process_id" with the process_id value for this sample given by the SampleManager.
        Note that although there are separate ``Sample`` and ``Task`` instances for different years of the same sample,
        the "process_id" field is harmonized across years.
        """
        if self.wrote_process_ids:
            return

        self.process_id = self.config["sample"]["process_id"]
        if self.process_id is None:
            self.wrote_process_ids = True
            return

        for syst_tag, merged_output in self.merged_outputs.items():
            logger.debug("[Task : add_process_id] Task '%s' : adding field 'process_id' with value %s in output file '%s'" % (self.name, self.process_id, merged_output))
            _rewrite_parquet_with_constant_column(
                merged_output,
                pa.field("process_id", pa.float64()),
                float(self.process_id),
                self.name,
                syst_tag,
            )
        

        self.wrote_process_ids = True

    
    def add_year(self):
        """
        Add a field "year" with the year for this sample, as taken from the SampleManager.
        Note that because the year is taken from the SampleManager, it is possible the "year" field
        is not the same as the year for the CMS sample (e.g. this might happen on purpose if you were missing a sample 
        for 2016 and used a sample from 2017 in its place).
        The "year" field is stored as a string.
        """
        if self.wrote_years:
            return

        self.year = self.config["sample"]["year"]

        for syst_tag, merged_output in self.merged_outputs.items():
            logger.debug("[Task : add_year] Task '%s' : adding field 'year' with value '%s' in output file '%s'." % (self.name, self.year, merged_output))
            _rewrite_parquet_with_constant_column(
                merged_output,
                pa.field("year", pa.string()),
                str(self.year),
                self.name,
                syst_tag,
            )


        self.wrote_years = True
