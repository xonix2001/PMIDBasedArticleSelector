import uuid
import json
import os
from pathlib import Path
from datetime import datetime
from flask import current_app
from app.services.pubmed_service import PubMedService

class TaskService:
    """任务管理服务"""
    
    def __init__(self):
        self.tasks = {}
        self.pubmed_service = PubMedService()
        self.tasks_file = Path.home() / ".pmid_selector_tasks.json"
        self._load_tasks()
    
    def _load_tasks(self):
        """从文件加载任务历史"""
        if self.tasks_file.exists():
            try:
                self.tasks = json.loads(self.tasks_file.read_text('utf-8'))
            except:
                self.tasks = {}
    
    def _save_tasks(self):
        """保存任务到文件"""
        try:
            self.tasks_file.write_text(json.dumps(self.tasks, ensure_ascii=False, indent=2), 'utf-8')
        except Exception as e:
            print(f"保存任务失败: {e}")
    
    def create_task(self, task_type, file_id, config):
        """创建新任务"""
        task_id = str(uuid.uuid4())
        
        task_info = {
            'task_id': task_id,
            'type': task_type,
            'file_id': file_id,
            'status': 'pending',
            'progress': 0,
            'message': '任务已创建',
            'created_at': datetime.now().isoformat(),
            'result_path': None
        }
        
        self.tasks[task_id] = task_info
        self._save_tasks()
        
        # 根据任务类型启动相应的处理
        self._start_task(task_id, task_type, file_id, config)
        
        return task_id
    
    def _start_task(self, task_id, task_type, file_id, config):
        """启动任务处理"""
        # 构建文件路径
        try:
            from flask import current_app
            upload_folder = os.path.join(current_app.instance_path, current_app.config['UPLOAD_FOLDER'])
        except RuntimeError:
            # 如果不在应用上下文中，使用默认路径
            upload_folder = 'instance/uploads'
            os.makedirs(upload_folder, exist_ok=True)
        
        # 查找文件
        file_path = None
        for filename in os.listdir(upload_folder):
            if filename.startswith(file_id):
                file_path = os.path.join(upload_folder, filename)
                break
        
        if not file_path:
            self.update_task_status(task_id, 'failed', 0, '找不到上传的文件')
            return
        
        # 根据任务类型调用相应的服务
        if task_type == 'basic':
            print(f"[{task_id}] 启动基础信息处理任务")
            self.update_task_status(task_id, 'running', 0, '正在启动基础信息处理...')
            self.pubmed_service.process_basic_info(file_path, config, task_id)
        elif task_type == 'filter':
            print(f"[{task_id}] 启动文献筛选任务")
            self.update_task_status(task_id, 'running', 0, '正在启动文献筛选...')
            self.pubmed_service.process_filter(file_path, config, task_id)
        elif task_type == 'extended':
            print(f"[{task_id}] 启动扩展信息处理任务")
            self.update_task_status(task_id, 'running', 0, '正在启动扩展信息处理...')
            self.pubmed_service.process_extended_info(file_path, config, task_id)
        else:
            self.update_task_status(task_id, 'failed', 0, f'不支持的任务类型: {task_type}')
    
    def update_task_status(self, task_id, status, progress, message, result_path=None):
        """更新任务状态"""
        if task_id in self.tasks:
            self.tasks[task_id]['status'] = status
            self.tasks[task_id]['progress'] = progress
            self.tasks[task_id]['message'] = message
            self.tasks[task_id]['updated_at'] = datetime.now().isoformat()
            
            if result_path:
                self.tasks[task_id]['result_path'] = result_path
            
            self._save_tasks()
    
    def get_task_status(self, task_id):
        """获取任务状态"""
        return self.tasks.get(task_id)
    
    def get_task_result(self, task_id):
        """获取任务结果文件路径"""
        task = self.tasks.get(task_id)
        if task and task.get('result_path'):
            return task['result_path']
        return None
    
    def get_all_tasks(self):
        """获取所有任务"""
        # 按创建时间倒序排列
        sorted_tasks = sorted(
            self.tasks.values(), 
            key=lambda x: x.get('created_at', ''), 
            reverse=True
        )
        return sorted_tasks[:50]  # 只返回最近50个任务
