import os
import sys
import threading
from pathlib import Path
from datetime import datetime

# 添加核心模块路径
core_path = str(Path(__file__).parent.parent.parent / 'core')
if core_path not in sys.path:
    sys.path.insert(0, core_path)

try:
    from base import PubMedDataProcessorBase
    from sort import PmidFilter
    from translator import translator
    from extended import PubMedDataProcessorExtended
except ImportError as e:
    print(f"导入核心模块失败: {e}")
    print(f"核心模块路径: {core_path}")
    raise

class PubMedService:
    """封装PubMed相关功能的服务类"""
    
    def __init__(self):
        self.current_task = None
    
    def process_basic_info(self, input_file_path, config, task_id):
        """处理基础信息"""
        def run_task():
            try:
                print(f"[{task_id}] 任务开始执行")
                
                # 导入socketio
                from app import socketio
                
                try:
                    print(f"[{task_id}] 尝试发送WebSocket进度更新: 开始处理")
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'running',
                        'progress': 0,
                        'message': '开始处理基础信息...'
                    })
                    print(f"[{task_id}] WebSocket进度更新发送成功: 开始处理")
                except Exception as ws_error:
                    print(f"[{task_id}] WebSocket发送失败: {ws_error}")
                
                print(f"[{task_id}] 开始处理基础信息")
                
                # 设置翻译器配置
                translator.api_base = config.get('translator_api_base', '')
                translator.api_key = config.get('translator_api_key', '')
                translator.model = config.get('translator_model', 'gpt-4o-mini')
                
                print(f"[{task_id}] 翻译器配置: API Base = {translator.api_base}, Model = {translator.model}")
                
                # 创建进度回调函数 - 同时更新WebSocket和数据库
                def progress_callback(current, total, message, percentage):
                    try:
                        print(f"[{task_id}] 进度回调被调用: {percentage}% - {message}")
                        
                        # 1. 发送WebSocket消息
                        try:
                            socketio.emit('task_progress', {
                                'task_id': task_id,
                                'status': 'running',
                                'progress': percentage,
                                'message': message
                            })
                            print(f"[{task_id}] WebSocket emit 调用成功: {percentage}%")
                        except Exception as ws_error:
                            print(f"[{task_id}] WebSocket emit 失败: {ws_error}")
                        
                        # 2. 更新数据库任务状态（关键修复！）
                        try:
                            from app.routes.api import get_task_service
                            task_service = get_task_service()
                            task_service.update_task_status(task_id, 'running', percentage, message)
                            print(f"[{task_id}] 数据库状态更新成功: {percentage}%")
                        except Exception as db_error:
                            print(f"[{task_id}] 数据库状态更新失败: {db_error}")
                        
                    except Exception as e:
                        print(f"[{task_id}] 进度更新失败: {e}")
                        import traceback
                        traceback.print_exc()
                
                # 创建处理器
                processor = PubMedDataProcessorBase(
                    config['email'], 
                    config['pubmed_api_key'],
                    progress_callback=progress_callback
                )
                
                # 生成输出文件路径
                output_dir = Path(input_file_path).parent
                output_filename = f"BasicInfo_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx"
                output_path = output_dir / output_filename
                
                try:
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'running',
                        'progress': 20,
                        'message': '正在获取PubMed数据...'
                    })
                    print(f"[{task_id}] WebSocket进度更新发送成功: 20%")
                except Exception as ws_error:
                    print(f"[{task_id}] WebSocket发送失败 (20%): {ws_error}")
                
                print(f"[{task_id}] 开始处理文件: {input_file_path}")
                print(f"[{task_id}] 输出路径: {output_path}")
                
                # 执行处理
                processor.run(input_file_path, str(output_path))
                
                try:
                    print(f"[{task_id}] 尝试发送WebSocket进度更新: 处理完成")
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'completed',
                        'progress': 100,
                        'message': '基础信息处理完成',
                        'result_path': str(output_path)
                    })
                    print(f"[{task_id}] WebSocket进度更新发送成功: 处理完成")
                except Exception as ws_error:
                    print(f"[{task_id}] WebSocket发送失败 (完成): {ws_error}")
                
                print(f"[{task_id}] 处理完成: {output_path}")
                
                # 更新任务状态
                def update_task_status():
                    try:
                        from app.routes.api import get_task_service
                        task_service = get_task_service()
                        task_service.update_task_status(task_id, 'completed', 100, '基础信息处理完成', str(output_path))
                        print(f"[{task_id}] 任务状态更新成功")
                    except Exception as e:
                        print(f"[{task_id}] 更新任务状态失败: {e}")
                
                update_task_status()
                
                return str(output_path)
                    
            except Exception as e:
                error_msg = f'处理失败: {str(e)}'
                print(f"[{task_id}] 错误: {error_msg}")
                
                try:
                    from app import socketio
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'failed',
                        'progress': 0,
                        'message': error_msg
                    })
                    
                    # 更新任务状态
                    def update_task_status():
                        try:
                            from app.routes.api import get_task_service
                            task_service = get_task_service()
                            task_service.update_task_status(task_id, 'failed', 0, error_msg)
                        except Exception as e:
                            print(f"更新任务状态失败: {e}")
                    
                    update_task_status()
                except Exception as final_error:
                    print(f"[{task_id}] 最终错误处理失败: {final_error}")
                
                raise e
        
        # 在新线程中运行任务
        thread = threading.Thread(target=run_task)
        thread.daemon = True
        thread.start()
        print(f"[{task_id}] 任务线程已启动")
    
    def process_filter(self, input_file_path, filter_config, task_id):
        """处理文献筛选"""
        def run_task():
            try:
                # 导入socketio
                from app import socketio
                
                socketio.emit('task_progress', {
                    'task_id': task_id,
                    'status': 'running',
                    'progress': 0,
                    'message': '开始筛选文献...'
                })
                
                print(f"[{task_id}] 开始文献筛选")
                
                # 默认的预警期刊列表
                bad_journal_list = [
                    'CANCERS', 'DIAGNOSTICS', 'ENVIRONMENTAL SCIENCE AND POLLUTION RESEARCH',
                    'FUEL', 'JOURNAL OF CLINICAL MEDICINE', 'JOURNAL OF PERSONALIZED MEDICINE',
                    'RADIOLOGIA MEDICA', 'BIOENGINEERED', 'CONNECTION SCIENCE',
                    'MULTIMEDIA TOOLS AND APPLICATIONS', 'PSYCHIATRIA DANUBINA'
                ]
                
                # 添加用户自定义的预警期刊
                custom_bad_journals = filter_config.get('bad_journals', [])
                if custom_bad_journals:
                    bad_journal_list.extend(custom_bad_journals)
                
                # 创建筛选器
                from sort import PmidFilter
                pmid_filter = PmidFilter(input_file_path, bad_journal_list)
                
                socketio.emit('task_progress', {
                    'task_id': task_id,
                    'status': 'running',
                    'progress': 30,
                    'message': '正在应用筛选条件...'
                })
                
                # 应用筛选条件
                filter_mode = filter_config.get('mode', 'citation')
                citation_percentage = filter_config.get('citation_percentage', 10)
                interested_journals = filter_config.get('interested_journals', [])
                
                if filter_mode == 'citation':
                    result_df = pmid_filter.filter_by_citation(citation_percentage)
                elif filter_mode == 'journal':
                    result_df = pmid_filter.filter_by_journal(interested_journals)
                elif filter_mode == 'both':
                    temp_df = pmid_filter.filter_by_journal(interested_journals)
                    result_df = pmid_filter.filter_by_citation(citation_percentage, temp_df)
                else:
                    raise ValueError("不支持的筛选模式")
                
                socketio.emit('task_progress', {
                    'task_id': task_id,
                    'status': 'running',
                    'progress': 80,
                    'message': '正在保存筛选结果...'
                })
                
                # 输出结果
                pmid_filter.output_result(result_df)
                
                # 生成结果文件路径
                output_dir = Path(input_file_path).parent
                result_filename = f"SortedPmid_{datetime.now().strftime('%Y%m%d_%H%M%S')}.txt"
                result_path = output_dir / result_filename
                
                socketio.emit('task_progress', {
                    'task_id': task_id,
                    'status': 'completed',
                    'progress': 100,
                    'message': f'筛选完成，共筛选出 {len(result_df)} 篇文献',
                    'result_path': str(result_path)
                })
                
                print(f"[{task_id}] 筛选完成: {result_path}")
                
                # 更新任务状态
                def update_task_status():
                    try:
                        from app.routes.api import get_task_service
                        task_service = get_task_service()
                        task_service.update_task_status(task_id, 'completed', 100, f'筛选完成，共筛选出 {len(result_df)} 篇文献', str(result_path))
                    except Exception as e:
                        print(f"更新任务状态失败: {e}")
                
                update_task_status()
                
                return str(result_path)
                    
            except Exception as e:
                error_msg = f'筛选失败: {str(e)}'
                print(f"[{task_id}] 错误: {error_msg}")
                
                try:
                    from app import socketio
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'failed',
                        'progress': 0,
                        'message': error_msg
                    })
                    
                    # 更新任务状态
                    def update_task_status():
                        try:
                            from app.routes.api import get_task_service
                            task_service = get_task_service()
                            task_service.update_task_status(task_id, 'failed', 0, error_msg)
                        except Exception as e:
                            print(f"更新任务状态失败: {e}")
                    
                    update_task_status()
                except:
                    pass
                
                raise e
        
        # 在新线程中运行任务
        thread = threading.Thread(target=run_task)
        thread.daemon = True
        thread.start()
        print(f"[{task_id}] 筛选任务线程已启动")
    
    def process_extended_info(self, input_file_path, config, task_id):
        """处理扩展信息（包含摘要和翻译）"""
        def run_task():
            try:
                print(f"[{task_id}] 扩展处理任务开始执行")
                
                # 导入socketio
                from app import socketio
                
                try:
                    print(f"[{task_id}] 发送WebSocket进度更新: 开始扩展处理")
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'running',
                        'progress': 0,
                        'message': '开始处理扩展信息（包含摘要和翻译）...'
                    })
                    print(f"[{task_id}] WebSocket进度更新发送成功: 开始扩展处理")
                except Exception as ws_error:
                    print(f"[{task_id}] WebSocket发送失败: {ws_error}")
                
                print(f"[{task_id}] 开始处理扩展信息")
                
                # 设置翻译器配置
                translator.api_base = config.get('translator_api_base', '')
                translator.api_key = config.get('translator_api_key', '')
                translator.model = config.get('translator_model', 'gpt-4o-mini')
                
                print(f"[{task_id}] 翻译器配置: API Base = {translator.api_base}, Model = {translator.model}")
                
                # 创建进度回调函数 - 同时更新WebSocket和数据库
                def progress_callback(current, total, message, percentage):
                    try:
                        print(f"[{task_id}] 进度回调被调用: {percentage}% - {message}")
                        
                        # 1. 发送WebSocket消息
                        try:
                            socketio.emit('task_progress', {
                                'task_id': task_id,
                                'status': 'running',
                                'progress': percentage,
                                'message': message
                            })
                            print(f"[{task_id}] WebSocket emit 调用成功: {percentage}%")
                        except Exception as ws_error:
                            print(f"[{task_id}] WebSocket emit 失败: {ws_error}")
                        
                        # 2. 更新数据库任务状态（关键修复！）
                        try:
                            from app.routes.api import get_task_service
                            task_service = get_task_service()
                            task_service.update_task_status(task_id, 'running', percentage, message)
                            print(f"[{task_id}] 数据库状态更新成功: {percentage}%")
                        except Exception as db_error:
                            print(f"[{task_id}] 数据库状态更新失败: {db_error}")
                        
                    except Exception as e:
                        print(f"[{task_id}] 进度更新失败: {e}")
                        import traceback
                        traceback.print_exc()
                
                # 创建扩展处理器
                processor = PubMedDataProcessorExtended(
                    config['email'], 
                    config['pubmed_api_key'],
                    progress_callback=progress_callback
                )
                
                # 生成输出文件路径
                output_dir = Path(input_file_path).parent
                output_filename = f"ExtendedInfo_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx"
                output_path = output_dir / output_filename
                
                socketio.emit('task_progress', {
                    'task_id': task_id,
                    'status': 'running',
                    'progress': 10,
                    'message': '正在获取PubMed扩展数据（标题、摘要、引用等）...'
                })
                
                print(f"[{task_id}] 开始处理文件: {input_file_path}")
                print(f"[{task_id}] 输出路径: {output_path}")
                
                # 执行扩展处理
                result_path = processor.run(input_file_path, str(output_path))
                
                try:
                    print(f"[{task_id}] 发送WebSocket进度更新: 扩展处理完成")
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'completed',
                        'progress': 100,
                        'message': '扩展信息处理完成（包含摘要翻译）',
                        'result_path': str(result_path)
                    })
                    print(f"[{task_id}] WebSocket进度更新发送成功: 扩展处理完成")
                except Exception as ws_error:
                    print(f"[{task_id}] WebSocket发送失败 (完成): {ws_error}")
                
                print(f"[{task_id}] 扩展处理完成: {result_path}")
                
                # 更新任务状态
                def update_task_status():
                    try:
                        from app.routes.api import get_task_service
                        task_service = get_task_service()
                        task_service.update_task_status(task_id, 'completed', 100, '扩展信息处理完成（包含摘要翻译）', str(result_path))
                        print(f"[{task_id}] 扩展任务状态更新成功")
                    except Exception as e:
                        print(f"[{task_id}] 更新扩展任务状态失败: {e}")
                
                update_task_status()
                
                return str(result_path)
                    
            except Exception as e:
                error_msg = f'扩展处理失败: {str(e)}'
                print(f"[{task_id}] 错误: {error_msg}")
                
                try:
                    from app import socketio
                    socketio.emit('task_progress', {
                        'task_id': task_id,
                        'status': 'failed',
                        'progress': 0,
                        'message': error_msg
                    })
                    
                    # 更新任务状态
                    def update_task_status():
                        try:
                            from app.routes.api import get_task_service
                            task_service = get_task_service()
                            task_service.update_task_status(task_id, 'failed', 0, error_msg)
                        except Exception as e:
                            print(f"更新任务状态失败: {e}")
                    
                    update_task_status()
                except Exception as final_error:
                    print(f"[{task_id}] 最终错误处理失败: {final_error}")
                
                raise e
        
        # 在新线程中运行任务
        thread = threading.Thread(target=run_task)
        thread.daemon = True
        thread.start()
        print(f"[{task_id}] 扩展处理任务线程已启动")