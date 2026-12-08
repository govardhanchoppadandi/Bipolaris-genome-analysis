from util import cmd_util, file_util
import os, time, json, traceback
from db.dao import task_dao, task_statistic_dao, task_work_path_dao, overlap_dao, collinear_dao, \
    shrinkage_expansion_dao, single_copy_dao, task_result_path_dao
from path_config import work_folder, result_folder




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
        save_task_error(task_id)
        return json.dumps({"error": e}), 500



def delete_task(request):
    request_data = request.get_json()
    task_id = request_data['task_id']
    del_task_by_id(task_id)




from example.gallery import gallery_list
example_task = ["b2f35873861c470f9f299b415e585044"]
def clear_task(request):
    request_data = request.get_json()
    keep_task_ids = []

    if "keep_task_ids" in request_data:
        keep_task_ids = request_data['keep_task_ids']
    keep_task_ids = list(keep_task_ids)
    keep_task_ids.append("50c893c4c1534328b9d5ae20c16bf832")
    g_list = gallery_list
    g_ids = []
    for g_dict in g_list:
        g_task_id = g_dict["task_id"]
        g_ids.append(g_task_id)


    # tss = task_dao.list_tasks()
    tss = task_dao.get_overtime_tasks()
    keep_task_id_list = []
    for ts in tss:
        if ts.id in g_ids:
            keep_task_id_list.append(ts.id)
            continue
        if ts.id in example_task:
            keep_task_id_list.append(ts.id)
            continue
        if ts.id in keep_task_ids:
            keep_task_id_list.append(ts.id)
            continue
        # if ts.status == "Done":
        del_task_by_id(ts.id)

    # 删除数据库中没有的文件夹
    twfs = os.listdir(work_folder)
    for twf in twfs:
        if twf not in keep_task_ids and twf not in g_ids and twf not in example_task:
            twf_path = os.path.join(work_folder, twf)
            cmd = "rm -rf " + twf_path
            cmd_util.call_cmd(cmd, "")

    trfs = os.listdir(result_folder)
    for trf in trfs:
        if trf not in keep_task_ids and trf not in g_ids and trf not in example_task:
            trf_path = os.path.join(result_folder, trf)
            cmd = "rm -rf " + trf_path
            cmd_util.call_cmd(cmd, "")
    return {"result": "success"}




def init_task_folder(task_id):
    task_work_path_dao.add_task_work_path(task_id)
    task_result_path_dao.add_task_result_path(task_id)


    # work folder
    task_work_folder = os.path.join(work_folder, task_id)
    file_util.create_folder(task_work_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "work_folder", task_work_folder)

    task_work_overlap_folder = os.path.join(task_work_folder, "overlap")
    file_util.create_folder(task_work_overlap_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "overlap_folder", task_work_overlap_folder)

    upload_diamond_db_folder = os.path.join(task_work_folder, "upload_diamond_db")
    file_util.create_folder(upload_diamond_db_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "upload_diamond_db_folder", upload_diamond_db_folder)

    format_fasta_folder = os.path.join(task_work_folder, "format_fasta")
    file_util.create_folder(format_fasta_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "format_fasta_folder", format_fasta_folder)

    diamond_result_folder = os.path.join(task_work_folder, "diamond_result")
    file_util.create_folder(diamond_result_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "diamond_result_folder", diamond_result_folder)

    format_work_gff_folder = os.path.join(task_work_folder, "format_gff")
    file_util.create_folder(format_work_gff_folder)
    task_work_path_dao.update_task_work_path_field(task_id, "format_gff_folder", format_work_gff_folder)




    # result folder
    task_result_folder = os.path.join(result_folder, task_id)
    file_util.create_folder(task_result_folder)
    task_result_path_dao.update_task_result_path_field(task_id, "result_folder", task_result_folder)

    task_result_overlap_folder = os.path.join(task_result_folder, "overlap")
    file_util.create_folder(task_result_overlap_folder)
    task_result_path_dao.update_task_result_path_field(task_id, "overlap_folder", task_result_overlap_folder)

    task_cluster_folder = os.path.join(task_result_folder, "cluster")
    file_util.create_folder(task_cluster_folder)
    task_result_path_dao.update_task_result_path_field(task_id, "cluster_folder", task_cluster_folder)

    task_download_folder = os.path.join(task_result_folder, "download")
    file_util.create_folder(task_download_folder)
    task_result_path_dao.update_task_result_path_field(task_id, "download_folder", task_download_folder)

    format_gff_result_folder = os.path.join(task_result_folder, "format_gff")
    file_util.create_folder(format_gff_result_folder)
    task_result_path_dao.update_task_result_path_field(task_id, "format_gff_folder", format_gff_result_folder)













def save_task_error(task_id):
    task_result_folder = os.path.join(result_folder, task_id)
    if not os.path.exists(task_result_folder):
        os.makedirs(task_result_folder)
    task_error_file = os.path.join(task_result_folder, "task_error.txt")
    fp = open(task_error_file, "a+")
    traceback.print_exc(file=fp)
    fp.close()
    task_dao.update_task_status(task_id, "error")







