import os, sys
sys.path.append(os.path.dirname(os.path.abspath(os.path.dirname(__file__))))
from flask import Flask
from api.species_api import species
from api.task_api import task
from api.ortho_api import ortho
from api.cluster_api import cluster
from api.collinear_api import collinear
from api.independent_api import independent
from api.tree_api import tree
from path_config import upload_folder, work_folder, result_folder, ref_db_folder, uniprot_folder,\
    ref_db_gff_folder, ref_db_image_folder, ref_db_diamond_folder, ref_db_protein_folder, ref_db_species_tree_folder





app = Flask(__name__, static_folder="../../data", static_url_path="/static")




app.register_blueprint(species)
app.register_blueprint(task)
app.register_blueprint(ortho)
app.register_blueprint(cluster)
app.register_blueprint(collinear)
app.register_blueprint(tree)
app.register_blueprint(independent)





def init_folder():
    if not os.path.exists(upload_folder):
        os.makedirs(upload_folder)
    if not os.path.exists(work_folder):
        os.makedirs(work_folder)
    if not os.path.exists(result_folder):
        os.makedirs(result_folder)
    if not os.path.exists(ref_db_folder):
        os.makedirs(ref_db_folder)
    if not os.path.exists(uniprot_folder):
        os.makedirs(uniprot_folder)
    if not os.path.exists(ref_db_gff_folder):
        os.makedirs(ref_db_gff_folder)
    if not os.path.exists(ref_db_image_folder):
        os.makedirs(ref_db_image_folder)
    if not os.path.exists(ref_db_diamond_folder):
        os.makedirs(ref_db_diamond_folder)
    if not os.path.exists(ref_db_protein_folder):
        os.makedirs(ref_db_protein_folder)
    if not os.path.exists(ref_db_species_tree_folder):
        os.makedirs(ref_db_species_tree_folder)





from db import database_init
if __name__ == '__main__':
    init_folder()
    # Database preservation: never clear data on API startup.
    app.run(debug=False, use_reloader=False, host='0.0.0.0', port=8102)





