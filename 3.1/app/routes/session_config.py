"""
会话级配置管理
每个浏览器会话独立保存配置
"""

from flask import Blueprint, request, jsonify, render_template, session
import json

session_config_bp = Blueprint('session_config', __name__)

@session_config_bp.route('/config', methods=['GET', 'POST'])
def session_config():
    """基于会话的配置管理"""
    
    if request.method == 'POST':
        config_data = {
            'email': request.form.get('email', ''),
            'pubmed_api_key': request.form.get('pubmed_api_key', ''),
            'translator_api_base': request.form.get('translator_api_base', ''),
            'translator_api_key': request.form.get('translator_api_key', ''),
            'translator_model': request.form.get('translator_model', 'gpt-4o-mini')
        }
        
        # 保存到会话中
        session['user_config'] = config_data
        session.permanent = True  # 设置会话持久化
        
        return jsonify({'success': True, 'message': '配置保存成功 (会话级)'})
    
    # GET请求 - 从会话加载配置
    config_data = session.get('user_config', {})
    return render_template('config.html', config=config_data)

def get_session_config():
    """获取当前会话的配置"""
    return session.get('user_config', {})