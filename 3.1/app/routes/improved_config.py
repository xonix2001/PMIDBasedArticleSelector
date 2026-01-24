"""
改进的配置管理路由
支持多用户配置隔离
"""

from flask import Blueprint, request, jsonify, render_template, session
from app.models.user_config import user_config_manager
import uuid

improved_config_bp = Blueprint('improved_config', __name__)

def get_or_create_user_id():
    """获取或创建用户ID"""
    if 'user_id' not in session:
        # 创建新用户ID
        session['user_id'] = user_config_manager.generate_user_id()
        session.permanent = True
        
        # 创建会话记录
        session_id = session.get('session_id', str(uuid.uuid4()))
        session['session_id'] = session_id
        user_config_manager.create_session(session_id, session['user_id'])
    
    # 更新会话活动时间
    if 'session_id' in session:
        user_config_manager.update_session_activity(session['session_id'])
    
    return session['user_id']

@improved_config_bp.route('/config', methods=['GET', 'POST'])
def improved_config():
    """改进的配置管理"""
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
            user_config_manager.save_config(user_id, config_data)
            return jsonify({
                'success': True, 
                'message': f'配置保存成功 (用户: {user_id[:8]}...)'
            })
        except Exception as e:
            return jsonify({
                'success': False, 
                'message': f'配置保存失败: {str(e)}'
            })
    
    # GET请求 - 加载用户配置
    config_data = user_config_manager.get_config(user_id)
    return render_template('config.html', config=config_data, user_id=user_id[:8])

def get_user_config():
    """获取当前用户配置 (供API使用)"""
    user_id = get_or_create_user_id()
    return user_config_manager.get_config(user_id)

@improved_config_bp.route('/api/user/info')
def user_info():
    """获取用户信息"""
    user_id = get_or_create_user_id()
    config = user_config_manager.get_config(user_id)
    
    return jsonify({
        'success': True,
        'user_id': user_id[:8] + '...',
        'has_pubmed_config': bool(config.get('email') and config.get('pubmed_api_key')),
        'has_translator_config': bool(config.get('translator_api_key')),
        'translator_model': config.get('translator_model', 'gpt-4o-mini')
    })