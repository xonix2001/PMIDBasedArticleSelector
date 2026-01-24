from flask import Blueprint, render_template, request, jsonify, current_app, send_file, session, send_from_directory
import os
import json
import uuid
from pathlib import Path

main_bp = Blueprint('main', __name__)

@main_bp.route('/')
def index():
    """主页"""
    user_id = get_or_create_user_id()
    return render_template('index.html', user_id=user_id)

@main_bp.route('/dashboard')
def dashboard():
    """工作台"""
    user_id = get_or_create_user_id()
    return render_template('dashboard.html', user_id=user_id)

@main_bp.route('/history')
def history():
    """历史记录"""
    return render_template('history.html')

@main_bp.route('/help')
def help_page():
    """帮助页面"""
    return render_template('help.html')

def get_or_create_user_id():
    """获取或创建用户会话ID"""
    if 'user_id' not in session:
        session['user_id'] = str(uuid.uuid4())[:8]  # 8位短ID
        session.permanent = True
    return session['user_id']

@main_bp.route('/config', methods=['GET', 'POST'])
def config():
    """配置管理 - 会话级隔离"""
    user_id = get_or_create_user_id()
    
    if request.method == 'POST':
        config_data = {
            'email': request.form.get('email', ''),
            'pubmed_api_key': request.form.get('pubmed_api_key', ''),
            'translator_api_base': request.form.get('translator_api_base', ''),
            'translator_api_key': request.form.get('translator_api_key', ''),
            'translator_model': request.form.get('translator_model', 'gpt-4o-mini')
        }
        
        try:
            # 保存到会话中
            session['user_config'] = config_data
            return jsonify({
                'success': True, 
                'message': f'配置保存成功 (用户: {user_id})',
                'user_id': user_id
            })
        except Exception as e:
            return jsonify({'success': False, 'message': f'配置保存失败: {str(e)}'})
    
    # GET请求 - 从会话加载配置
    config_data = session.get('user_config', {})
    
    # 如果会话中没有配置，尝试从全局文件加载作为默认值
    if not config_data:
        config_file = Path.home() / ".pmid_selector_web_config.json"
        if config_file.exists():
            try:
                config_data = json.loads(config_file.read_text('utf-8'))
            except:
                pass
    
    return render_template('config.html', config=config_data, user_id=user_id)