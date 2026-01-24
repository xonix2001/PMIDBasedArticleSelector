"""
用户配置数据模型
支持多用户配置隔离
"""

import json
import sqlite3
import hashlib
from pathlib import Path
from datetime import datetime

class UserConfigManager:
    """用户配置管理器"""
    
    def __init__(self, db_path=None):
        if db_path is None:
            db_path = Path.home() / ".pmid_selector_users.db"
        self.db_path = db_path
        self._init_db()
    
    def _init_db(self):
        """初始化数据库"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        # 创建用户配置表
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS user_configs (
                id INTEGER PRIMARY KEY AUTOINCREMENT,
                user_id TEXT UNIQUE NOT NULL,
                email TEXT,
                pubmed_api_key TEXT,
                translator_api_base TEXT,
                translator_api_key TEXT,
                translator_model TEXT DEFAULT 'gpt-4o-mini',
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                updated_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP
            )
        ''')
        
        # 创建会话表
        cursor.execute('''
            CREATE TABLE IF NOT EXISTS user_sessions (
                session_id TEXT PRIMARY KEY,
                user_id TEXT NOT NULL,
                created_at TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                last_active TIMESTAMP DEFAULT CURRENT_TIMESTAMP,
                FOREIGN KEY (user_id) REFERENCES user_configs (user_id)
            )
        ''')
        
        conn.commit()
        conn.close()
    
    def generate_user_id(self, identifier=None):
        """生成用户ID"""
        if identifier is None:
            # 使用时间戳和随机数生成
            import uuid
            identifier = str(uuid.uuid4())
        
        # 生成哈希ID
        return hashlib.md5(identifier.encode()).hexdigest()[:16]
    
    def save_config(self, user_id, config_data):
        """保存用户配置"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            INSERT OR REPLACE INTO user_configs 
            (user_id, email, pubmed_api_key, translator_api_base, 
             translator_api_key, translator_model, updated_at)
            VALUES (?, ?, ?, ?, ?, ?, ?)
        ''', (
            user_id,
            config_data.get('email', ''),
            config_data.get('pubmed_api_key', ''),
            config_data.get('translator_api_base', ''),
            config_data.get('translator_api_key', ''),
            config_data.get('translator_model', 'gpt-4o-mini'),
            datetime.now().isoformat()
        ))
        
        conn.commit()
        conn.close()
    
    def get_config(self, user_id):
        """获取用户配置"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            SELECT email, pubmed_api_key, translator_api_base, 
                   translator_api_key, translator_model
            FROM user_configs WHERE user_id = ?
        ''', (user_id,))
        
        result = cursor.fetchone()
        conn.close()
        
        if result:
            return {
                'email': result[0] or '',
                'pubmed_api_key': result[1] or '',
                'translator_api_base': result[2] or '',
                'translator_api_key': result[3] or '',
                'translator_model': result[4] or 'gpt-4o-mini'
            }
        return {}
    
    def create_session(self, session_id, user_id):
        """创建用户会话"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            INSERT OR REPLACE INTO user_sessions 
            (session_id, user_id, last_active)
            VALUES (?, ?, ?)
        ''', (session_id, user_id, datetime.now().isoformat()))
        
        conn.commit()
        conn.close()
    
    def get_user_by_session(self, session_id):
        """根据会话ID获取用户ID"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            SELECT user_id FROM user_sessions 
            WHERE session_id = ?
        ''', (session_id,))
        
        result = cursor.fetchone()
        conn.close()
        
        return result[0] if result else None
    
    def update_session_activity(self, session_id):
        """更新会话活动时间"""
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            UPDATE user_sessions 
            SET last_active = ? 
            WHERE session_id = ?
        ''', (datetime.now().isoformat(), session_id))
        
        conn.commit()
        conn.close()
    
    def cleanup_old_sessions(self, days=30):
        """清理旧会话"""
        from datetime import timedelta
        cutoff_date = (datetime.now() - timedelta(days=days)).isoformat()
        
        conn = sqlite3.connect(self.db_path)
        cursor = conn.cursor()
        
        cursor.execute('''
            DELETE FROM user_sessions 
            WHERE last_active < ?
        ''', (cutoff_date,))
        
        conn.commit()
        conn.close()

# 全局实例
user_config_manager = UserConfigManager()