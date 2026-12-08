import json
from db.table import Task
from db.database_init import get_session
import traceback



def add_task(task_id, task_name, e_value, inflation_value, ortho_type, do_collinear, do_shrink_exp, do_annotation, protein_reaction, cluster_relationship, sp_fasta_json, sp_gff_json, sp_kingdom_json, sp_time_list, do_phylogenetic, phylogenetic_model):
    session = get_session()
    t = Task(id=task_id, name=task_name, e_value=e_value, inflation_value=inflation_value, ortho_type=ortho_type, collinear=do_collinear, shrink_exp=do_shrink_exp, sp_fasta=sp_fasta_json,
             annotation=do_annotation, protein_reaction=protein_reaction, cluster_relationship=cluster_relationship, sp_gff=sp_gff_json, sp_kingdom=sp_kingdom_json, sp_time_list=sp_time_list,
             phylogenetic=do_phylogenetic, phylogenetic_model=phylogenetic_model)
    session.add(t)
    session.commit()
    session.close()



def get_task(task_id):
    t = None
    session = get_session()
    try:
        t = session.query(Task).filter(Task.id == task_id).first()
        session.close()
    except Exception as e:
        traceback.print_exc()
    finally:
        session.close()
    return t



def list_tasks():
    session = get_session()
    ts = session.query(Task).all()
    session.close()
    return ts




def delete_task(task_id):
    session = get_session()
    session.query(Task).filter(Task.id == task_id).delete(synchronize_session=False)
    session.commit()
    session.close()



def is_task_exist(task_id):
    session = get_session()
    flag = False
    task = session.query(Task).filter(Task.id == task_id).first()
    if task:
        flag = True
    session.close()
    return flag




def update_task_items(task_id, items):
    session = get_session()
    db_items = {}
    for i_name in items.keys():
        db_items[i_name] = items[i_name]
    if db_items:
        session.query(Task).filter(Task.id == task_id).update(db_items)
        session.commit()
    session.close()



def update_task_status(task_id, status_name):
    session = get_session()
    try:
        t = get_task(task_id)
        all_status = json.loads(t.all_status)
        for status in all_status:
            key = list((status.keys()))[0]
            percent = status[key]
            if status_name == key:
                session.query(Task).filter(Task.id == task_id).update({"status": key, "percent": percent})
                session.commit()
                session.close()
                return
        session.close()
    except Exception as e:
        traceback.print_exc()
    finally:
        if session is not None:
            session.close()





def update_task_field(task_id, f_k, f_v):
    session = get_session()
    try:
        session.query(Task).filter(Task.id == task_id).update({f_k: f_v})
        session.commit()
        session.close()
    except Exception as e:
        traceback.print_exc()
    finally:
        if session is not None:
            session.close()





def update_error_msg(task_id, error_msg):
    session = get_session()
    try:
        session.query(Task).filter(Task.id == task_id).update({"error_msg": error_msg})
        session.commit()
        session.close()
    except Exception as e:
        traceback.print_exc()
    finally:
        if session is not None:
            session.close()



# https://www.finclip.com/news/f/9652.html
import datetime
def get_overtime_tasks():
    tasks = []
    session = get_session()
    try:
        now = datetime.datetime.now()
        tasks = session.query(Task).filter(Task.task_date <= now - datetime.timedelta(days=5), Task.id != "50c893c4c1534328b9d5ae20c16bf832").all()

    except Exception as e:
        traceback.print_exc()
    finally:
        if session is not None:
            session.close()

    return tasks






# def get_feature_image(session, sc_id, matrix_id, image_type, feature_name, tags, group_name, group_value):
#     # 动态添加查询条件 https://blog.csdn.net/qq_45632139/article/details/108854713
#     conditions = {"sc_id": sc_id, "image_type": image_type, "feature_name": feature_name, "matrix_id": matrix_id, "tags": tags, "group_name": group_name}
#     if group_value:
#         conditions["group_value"] = group_value
#     filters = []
#     for k, v in conditions.items():
#         if v:
#             filters.append(getattr(MarkerFeatureImage, k) == v)
#     image = session.query(MarkerFeatureImage).filter(*filters).first()
#     return image






