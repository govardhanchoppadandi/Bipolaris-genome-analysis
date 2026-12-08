import os, sys
sys.path.append(os.path.dirname(os.path.abspath(os.path.dirname(__file__))))
import cmd_util, task_util
import time, json, traceback
from db.dao import task_dao, task_statistic_dao, task_work_path_dao, overlap_dao, collinear_dao, shrinkage_expansion_dao, single_copy_dao
from path_config import work_folder, result_folder






from example.gallery import gallery_list


def del_task_by_id(task_id):
    if task_id == "50c893c4c1534328b9d5ae20c16bf832":
        return
    try:
        cmd_rm_work_folder = "rm -rf  " + os.path.join(work_folder, task_id)
        cmd_util.call_cmd(cmd_rm_work_folder, task_id)

        cmd_rm_result_folder = "rm -rf  " + os.path.join(result_folder, task_id)
        cmd_util.call_cmd(cmd_rm_result_folder, task_id)

        task_statistic_dao.delete_task_statistic(task_id)
        task_work_path_dao.delete_task_work_path(task_id)
        overlap_dao.delete_overlaps(task_id)
        collinear_dao.delete_collinears(task_id)
        task_dao.delete_task(task_id)
        shrinkage_expansion_dao.delete_task_ses(task_id)
        single_copy_dao.delete_single_copy(task_id)
        time.sleep(2)
    except Exception as e:
        task_util.save_task_error(task_id)
        return json.dumps({"error": e}), 500






def clear_task_cmd():
    keep_task_ids = ["50c893c4c1534328b9d5ae20c16bf832"]
    g_list = gallery_list
    for g_dict in g_list:
        g_task_id = g_dict["task_id"]
        keep_task_ids.append(g_task_id)

    # tss = task_dao.list_tasks()
    tss = task_dao.get_overtime_tasks()

    overtime_task_ids = [] # 过期的任务id

    # delete task in db
    for ts in tss:
        overtime_task_ids.append(ts.id)
        if ts.id in keep_task_ids:
            continue
        # if ts.status == "done":
        del_task_by_id(ts.id)

    # delete task in folder
    twfs = os.listdir(work_folder)
    for twf in twfs:
        if twf not in keep_task_ids and  twf in overtime_task_ids:
            twf_path = os.path.join(work_folder, twf)
            cmd = "rm -rf " + twf_path
            cmd_util.call_cmd(cmd, "")

    trfs = os.listdir(result_folder)
    for trf in trfs:
        if trf not in keep_task_ids and trf in overtime_task_ids:
            trf_path = os.path.join(result_folder, trf)
            cmd = "rm -rf " + trf_path
            cmd_util.call_cmd(cmd, "")


clear_task_cmd()
















