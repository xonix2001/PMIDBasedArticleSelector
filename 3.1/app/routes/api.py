from flask import Blueprint, request, jsonify, current_app, send_file, session
from werkzeug.utils import secure_filename
import os
import uuid
import json
from pathlib import Path

# 延迟导入避免循环依赖
def get_task_service():
    from app.services.task_service import TaskService
    if not hasattr(get_task_service, '_instance'):
        get_task_service._instance = TaskService()
    return get_task_service._instance

api_bp = Blueprint('api', __name__)

def allowed_file(filename, allowed_extensions):
    return '.' in filename and filename.rsplit('.', 1)[1].lower() in allowed_extensions

@api_bp.route('/upload', methods=['POST'])
def upload_file():
    """文件上传接口"""
    if 'file' not in request.files:
        return jsonify({'success': False, 'message': '没有选择文件'})
    
    file = request.files['file']
    if file.filename == '':
        return jsonify({'success': False, 'message': '没有选择文件'})
    
    file_type = request.form.get('type', 'pmid')  # pmid 或 excel
    allowed_extensions = {'txt'} if file_type == 'pmid' else {'xlsx', 'xls'}
    
    if file and allowed_file(file.filename, allowed_extensions):
        filename = secure_filename(file.filename)
        file_id = str(uuid.uuid4())
        file_path = os.path.join(current_app.instance_path, current_app.config['UPLOAD_FOLDER'], f"{file_id}_{filename}")
        file.save(file_path)
        
        return jsonify({
            'success': True, 
            'file_id': file_id,
            'filename': filename,
            'message': '文件上传成功'
        })
    
    return jsonify({'success': False, 'message': '不支持的文件格式'})

@api_bp.route('/process/basic', methods=['POST'])
def process_basic():
    """基础信息处理"""
    data = request.get_json()
    file_id = data.get('file_id')
    
    if not file_id:
        return jsonify({'success': False, 'message': '缺少文件ID'})
    
    # 获取配置
    config = _get_config()
    if not config.get('email') or not config.get('pubmed_api_key'):
        return jsonify({'success': False, 'message': '请先配置PubMed API信息'})
    
    # 创建任务
    task_service = get_task_service()
    task_id = task_service.create_task('basic', file_id, config)
    
    return jsonify({
        'success': True,
        'task_id': task_id,
        'message': '任务已创建，正在处理中...'
    })

@api_bp.route('/process/filter', methods=['POST'])
def process_filter():
    """文献筛选处理"""
    data = request.get_json()
    file_id = data.get('file_id')
    filter_config = data.get('filter_config', {})
    
    if not file_id:
        return jsonify({'success': False, 'message': '缺少文件ID'})
    
    # 创建任务
    task_service = get_task_service()
    task_id = task_service.create_task('filter', file_id, filter_config)
    
    return jsonify({
        'success': True,
        'task_id': task_id,
        'message': '筛选任务已创建，正在处理中...'
    })

@api_bp.route('/process/extended', methods=['POST'])
def process_extended():
    """扩展信息处理"""
    data = request.get_json()
    file_id = data.get('file_id')
    
    if not file_id:
        return jsonify({'success': False, 'message': '缺少文件ID'})
    
    # 获取配置
    config = _get_config()
    if not config.get('email') or not config.get('pubmed_api_key'):
        return jsonify({'success': False, 'message': '请先配置PubMed API信息'})
    
    if not config.get('translator_api_key'):
        return jsonify({'success': False, 'message': '请先配置翻译API信息'})
    
    # 创建任务
    task_service = get_task_service()
    task_id = task_service.create_task('extended', file_id, config)
    
    return jsonify({
        'success': True,
        'task_id': task_id,
        'message': '扩展处理任务已创建，正在处理中...'
    })

@api_bp.route('/task/<task_id>/status', methods=['GET'])
def get_task_status(task_id):
    """获取任务状态"""
    task_service = get_task_service()
    status = task_service.get_task_status(task_id)
    if status:
        return jsonify({'success': True, 'status': status})
    return jsonify({'success': False, 'message': '任务不存在'})

@api_bp.route('/task/<task_id>/result', methods=['GET'])
def download_result(task_id):
    """下载任务结果"""
    task_service = get_task_service()
    result_path = task_service.get_task_result(task_id)
    if result_path and os.path.exists(result_path):
        return send_file(result_path, as_attachment=True)
    return jsonify({'success': False, 'message': '结果文件不存在'})

@api_bp.route('/tasks', methods=['GET'])
def get_tasks():
    """获取任务列表"""
    task_service = get_task_service()
    tasks = task_service.get_all_tasks()
    return jsonify({'success': True, 'tasks': tasks})

@api_bp.route('/user/info', methods=['GET'])
def get_user_info():
    """获取当前用户信息"""
    user_id = _get_user_id()
    config = _get_config()
    
    return jsonify({
        'success': True,
        'user_id': user_id,
        'has_pubmed_config': bool(config.get('email') and config.get('pubmed_api_key')),
        'has_translator_config': bool(config.get('translator_api_key')),
        'translator_model': config.get('translator_model', 'gpt-4o-mini'),
        'config_source': 'session' if session.get('user_config') else 'global'
    })

def _get_config():
    """获取当前用户的配置信息"""
    # 优先从会话获取配置
    config = session.get('user_config', {})
    
    # 如果会话中没有配置，从全局文件加载作为默认值
    if not config:
        config_file = Path.home() / ".pmid_selector_web_config.json"
        if config_file.exists():
            try:
                config = json.loads(config_file.read_text('utf-8'))
            except:
                pass
    
    return config

def _get_user_id():
    """获取当前用户ID"""
    if 'user_id' not in session:
        session['user_id'] = str(uuid.uuid4())[:8]
        session.permanent = True
    return session['user_id']