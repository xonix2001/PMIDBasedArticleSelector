"""
简化的应用配置
"""
import os

class Config:
    """应用配置"""
    SECRET_KEY = os.environ.get('SECRET_KEY', 'dev-secret-key-change-in-production')
    
    # 文件上传配置
    UPLOAD_FOLDER = 'uploads'
    MAX_CONTENT_LENGTH = 50 * 1024 * 1024  # 50MB
    
    # 开发/生产环境自动检测
    DEBUG = os.environ.get('FLASK_ENV') != 'production'
