#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
PMIDBasedArticleSelector WebUI
启动脚本
"""

import os
import sys
import subprocess

def check_dependencies():
    """检查并安装依赖"""
    try:
        import flask
        import flask_socketio
        import pandas
        import openpyxl
        import requests
        import openai
        import tqdm
        import Bio
    except ImportError as e:
        print(f"缺少依赖: {e}")
        print("正在安装依赖...")
        try:
            subprocess.check_call([sys.executable, '-m', 'pip', 'install', '-r', 'requirements.txt'])
            print("依赖安装完成!")
        except subprocess.CalledProcessError:
            print("依赖安装失败，请手动运行: pip install -r requirements.txt")
            sys.exit(1)

def main():
    print("=" * 60)
    print("PMIDBasedArticleSelector WebUI")
    print("=" * 60)
    
    # 检查依赖
    check_dependencies()
    
    try:
        from app import create_app, socketio
    except ImportError as e:
        print(f"导入失败: {e}")
        print("请确保已安装所有依赖")
        sys.exit(1)

    app = create_app()
    
    print("访问地址: http://localhost:5000")
    print("按 Ctrl+C 停止服务器")
    print("=" * 60)
    
    try:
        # 使用SocketIO运行应用
        socketio.run(app, host='0.0.0.0', port=5000, debug=app.config['DEBUG'], allow_unsafe_werkzeug=True)
    except Exception as e:
        print(f"启动失败: {e}")
        print("请检查端口5000是否被占用")
        sys.exit(1)

if __name__ == '__main__':
    main()
