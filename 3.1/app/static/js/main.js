// 主JavaScript文件

// Socket.IO连接
let socket;
try {
    // 强制使用websocket传输，禁用polling
    socket = io({
        transports: ['websocket', 'polling'],
        upgrade: true,
        rememberUpgrade: true
    });
    
    socket.on('connect', function() {
        console.log('✅ WebSocket连接成功');
        console.log('🔗 传输方式:', socket.io.engine.transport.name);
        console.log('🆔 Socket ID:', socket.id);
    });
    
    socket.on('disconnect', function() {
        console.log('🔌 WebSocket连接断开');
    });
    
    // 监听传输方式升级
    socket.io.on('upgrade', function() {
        console.log('⬆️ 传输方式升级到:', socket.io.engine.transport.name);
    });
    
    // 监听任务进度更新
    socket.on('task_progress', function(data) {
        console.log('📊 收到WebSocket任务进度更新:', data);
        console.log('📊 当前任务ID:', window.currentTaskId);
        console.log('📊 消息任务ID:', data.task_id);
        console.log('📊 任务ID匹配:', window.currentTaskId === data.task_id);
        updateTaskProgress(data);
    });
    
    // 监听调试消息
    socket.on('debug_message', function(data) {
        console.log('🐛 收到调试消息:', data);
    });
    
    socket.on('connect_error', function(error) {
        console.error('❌ WebSocket连接错误:', error);
    });
    
    // 监听所有事件（调试用）
    socket.onAny((event, ...args) => {
        if (event !== 'connect' && event !== 'disconnect') {
            console.log('🔔 收到事件:', event, args);
        }
    });
    
} catch (e) {
    console.error('❌ Socket.IO初始化失败:', e);
}

// 文件上传处理
function setupFileUpload(uploadAreaId, fileInputId, fileType) {
    const uploadArea = document.getElementById(uploadAreaId);
    const fileInput = document.getElementById(fileInputId);
    
    if (!uploadArea || !fileInput) {
        console.error('上传元素未找到:', uploadAreaId, fileInputId);
        return;
    }
    
    // 点击上传区域触发文件选择
    uploadArea.addEventListener('click', () => fileInput.click());
    
    // 文件选择后处理
    fileInput.addEventListener('change', function() {
        if (this.files.length > 0) {
            uploadFile(this.files[0], fileType);
        }
    });
    
    // 拖拽上传
    uploadArea.addEventListener('dragover', function(e) {
        e.preventDefault();
        this.classList.add('dragover');
    });
    
    uploadArea.addEventListener('dragleave', function() {
        this.classList.remove('dragover');
    });
    
    uploadArea.addEventListener('drop', function(e) {
        e.preventDefault();
        this.classList.remove('dragover');
        
        if (e.dataTransfer.files.length > 0) {
            uploadFile(e.dataTransfer.files[0], fileType);
        }
    });
}

// 上传文件到服务器
function uploadFile(file, fileType) {
    const formData = new FormData();
    formData.append('file', file);
    formData.append('type', fileType);
    
    // 显示上传进度
    showUploadProgress(file.name);
    
    fetch('/api/upload', {
        method: 'POST',
        body: formData
    })
    .then(response => response.json())
    .then(data => {
        hideUploadProgress();
        
        if (data.success) {
            showAlert('success', '文件上传成功: ' + data.filename);
            // 保存文件ID供后续使用
            window.currentFileId = data.file_id;
            window.currentFileName = data.filename;
            
            // 显示文件信息
            displayUploadedFile(data.filename, data.file_id);
        } else {
            showAlert('danger', '上传失败: ' + data.message);
        }
    })
    .catch(error => {
        hideUploadProgress();
        showAlert('danger', '上传出错: ' + error);
    });
}

// 显示上传进度
function showUploadProgress(filename) {
    const progressHtml = `
        <div id="uploadProgress" class="alert alert-info">
            <div class="d-flex align-items-center">
                <div class="spinner-border spinner-border-sm me-2" role="status"></div>
                <span>正在上传 ${filename}...</span>
            </div>
        </div>
    `;
    
    const container = document.querySelector('.container');
    if (container) {
        container.insertAdjacentHTML('afterbegin', progressHtml);
    }
}

// 隐藏上传进度
function hideUploadProgress() {
    const progress = document.getElementById('uploadProgress');
    if (progress) {
        progress.remove();
    }
}

// 显示已上传的文件
function displayUploadedFile(filename, fileId) {
    const fileDisplay = document.getElementById('uploadedFileDisplay');
    if (fileDisplay) {
        fileDisplay.innerHTML = `
            <div class="file-item">
                <i class="bi bi-file-earmark-text file-icon"></i>
                <div class="file-info">
                    <div class="file-name">${filename}</div>
                    <div class="file-size">文件ID: ${fileId.substring(0, 8)}...</div>
                </div>
                <i class="bi bi-check-circle text-success" style="font-size: 1.5rem;"></i>
            </div>
        `;
        fileDisplay.style.display = 'block';
        
        // 启用处理按钮
        updateButtonStates();
    }
}

// 更新按钮状态
function updateButtonStates() {
    const basicBtn = document.getElementById('processBasicBtn');
    const filterBtn = document.getElementById('processFilterBtn');
    const extendedBtn = document.getElementById('processExtendedBtn');
    
    // 检查用户配置状态
    fetch('/api/user/info')
        .then(response => response.json())
        .then(data => {
            if (data.success) {
                // 基础处理按钮：需要PubMed配置和文件
                if (basicBtn) {
                    basicBtn.disabled = !data.has_pubmed_config || !window.currentFileId;
                }
                
                // 扩展处理按钮：需要PubMed配置、翻译配置和文件
                if (extendedBtn) {
                    extendedBtn.disabled = !data.has_pubmed_config || !data.has_translator_config || !window.currentFileId;
                }
                
                // 筛选按钮：只需要文件
                if (filterBtn) {
                    filterBtn.disabled = !window.currentFileId;
                }
            }
        })
        .catch(error => {
            console.error('获取用户配置失败:', error);
            // 如果获取配置失败，至少检查文件是否存在
            if (basicBtn) {
                basicBtn.disabled = !window.currentFileId;
            }
            if (extendedBtn) {
                extendedBtn.disabled = !window.currentFileId;
            }
            if (filterBtn) {
                filterBtn.disabled = !window.currentFileId;
            }
        });
}

// 更新任务进度显示
function updateTaskProgress(data) {
    console.log('🔄 updateTaskProgress 被调用:', data);
    
    // 临时注释掉任务ID检查，看看是否是这个问题
    /*
    if (window.currentTaskId && data.task_id !== window.currentTaskId) {
        console.log('⚠️ 忽略其他任务的进度更新 - 当前任务:', window.currentTaskId, '消息任务:', data.task_id);
        return;
    }
    */
    
    console.log('✅ 处理任务进度更新:', data.progress + '%');
    
    const progressBar = document.getElementById('taskProgress');
    const statusText = document.getElementById('taskStatus');
    const resultSection = document.getElementById('resultSection');
    
    console.log('🔍 DOM元素检查:');
    console.log('  - progressBar:', progressBar);
    console.log('  - statusText:', statusText);
    console.log('  - resultSection:', resultSection);
    
    if (progressBar) {
        console.log('📊 更新进度条前 - 当前宽度:', progressBar.style.width);
        console.log('📊 更新进度条前 - 当前文本:', progressBar.textContent);
        
        progressBar.style.width = data.progress + '%';
        progressBar.textContent = data.progress + '%';
        progressBar.setAttribute('aria-valuenow', data.progress);
        
        console.log('📊 更新进度条后 - 新宽度:', progressBar.style.width);
        console.log('📊 更新进度条后 - 新文本:', progressBar.textContent);
        
        // 强制重绘
        progressBar.offsetHeight; // 触发重绘
        
        // 根据状态改变进度条颜色
        progressBar.className = 'progress-bar';
        if (data.status === 'completed') {
            progressBar.classList.add('bg-success');
        } else if (data.status === 'failed') {
            progressBar.classList.add('bg-danger');
        } else if (data.status === 'running') {
            progressBar.classList.add('bg-primary', 'progress-bar-striped', 'progress-bar-animated');
        }
        
        console.log('📊 进度条类名:', progressBar.className);
        
    } else {
        console.error('❌ 找不到进度条元素 taskProgress');
    }
    
    if (statusText) {
        console.log('📝 更新状态文本前:', statusText.textContent);
        statusText.textContent = data.message;
        console.log('📝 更新状态文本后:', statusText.textContent);
    } else {
        console.error('❌ 找不到状态文本元素 taskStatus');
    }
    
    // 如果任务完成，显示下载按钮
    if (data.status === 'completed' && data.result_path && resultSection) {
        const resultContent = document.getElementById('resultContent');
        if (resultContent) {
            resultContent.innerHTML = `
                <div class="alert alert-success">
                    <i class="bi bi-check-circle"></i> 处理完成！
                </div>
                <a href="/api/task/${data.task_id}/result" class="btn btn-success btn-lg" target="_blank">
                    <i class="bi bi-download"></i> 下载结果
                </a>
                <div class="mt-2">
                    <small class="text-muted">文件路径: ${data.result_path}</small>
                </div>
            `;
        }
        resultSection.style.display = 'block';
    }
    
    // 如果任务失败，显示错误信息
    if (data.status === 'failed' && resultSection) {
        const resultContent = document.getElementById('resultContent');
        if (resultContent) {
            resultContent.innerHTML = `
                <div class="alert alert-danger">
                    <i class="bi bi-exclamation-triangle"></i> ${data.message}
                </div>
            `;
        }
        resultSection.style.display = 'block';
    }
}

// 显示提示信息
function showAlert(type, message) {
    const alertDiv = document.createElement('div');
    alertDiv.className = `alert alert-${type} alert-dismissible fade show`;
    alertDiv.innerHTML = `
        ${message}
        <button type="button" class="btn-close" data-bs-dismiss="alert"></button>
    `;
    
    const container = document.querySelector('.container');
    if (container) {
        container.insertBefore(alertDiv, container.firstChild);
        
        // 5秒后自动关闭
        setTimeout(() => alertDiv.remove(), 5000);
    }
}

// 格式化文件大小
function formatFileSize(bytes) {
    if (bytes === 0) return '0 Bytes';
    const k = 1024;
    const sizes = ['Bytes', 'KB', 'MB', 'GB'];
    const i = Math.floor(Math.log(bytes) / Math.log(k));
    return Math.round(bytes / Math.pow(k, i) * 100) / 100 + ' ' + sizes[i];
}

// 格式化日期时间
function formatDateTime(dateString) {
    const date = new Date(dateString);
    return date.toLocaleString('zh-CN', {
        year: 'numeric',
        month: '2-digit',
        day: '2-digit',
        hour: '2-digit',
        minute: '2-digit'
    });
}

// 页面加载完成后初始化
document.addEventListener('DOMContentLoaded', function() {
    console.log('PMIDBasedArticleSelector WebUI 已加载');
    
    // 获取并显示用户信息
    loadUserInfo();
});

// 加载用户信息
function loadUserInfo() {
    fetch('/api/user/info')
        .then(response => response.json())
        .then(data => {
            if (data.success) {
                console.log('用户信息:', data);
                updateUserStatus(data);
            }
        })
        .catch(error => {
            console.log('获取用户信息失败:', error);
            // 显示错误信息
            const userInfo = document.getElementById('userInfo');
            const configStatus = document.getElementById('configStatus');
            if (userInfo) {
                userInfo.innerHTML = '<span class="text-danger">加载失败</span>';
            }
            if (configStatus) {
                configStatus.innerHTML = '<span class="text-danger">加载失败</span>';
            }
        });
}

// 更新用户状态显示
function updateUserStatus(userInfo) {
    // 更新用户信息显示
    const userInfoElement = document.getElementById('userInfo');
    if (userInfoElement) {
        userInfoElement.innerHTML = `
            <div class="d-flex align-items-center">
                <i class="bi bi-person-badge me-2"></i>
                <div>
                    <strong>用户ID:</strong> ${userInfo.user_id}<br>
                    <small class="text-muted">配置来源: ${userInfo.config_source === 'session' ? '会话级' : '全局默认'}</small>
                </div>
            </div>
        `;
    }
    
    // 更新配置状态显示
    const configStatusElement = document.getElementById('configStatus');
    if (configStatusElement) {
        const pubmedStatus = userInfo.has_pubmed_config ? 
            '<span class="badge bg-success">✓ 已配置</span>' : 
            '<span class="badge bg-danger">✗ 未配置</span>';
        
        const translatorStatus = userInfo.has_translator_config ? 
            '<span class="badge bg-success">✓ 已配置</span>' : 
            '<span class="badge bg-warning">⚠ 未配置</span>';
        
        configStatusElement.innerHTML = `
            <div>
                <div class="mb-2">
                    <strong>PubMed API:</strong> ${pubmedStatus}
                </div>
                <div class="mb-2">
                    <strong>翻译API:</strong> ${translatorStatus}
                </div>
                ${!userInfo.has_pubmed_config ? 
                    '<small class="text-muted">请先到<a href="/config">配置页面</a>设置API密钥</small>' : 
                    '<small class="text-success">配置完成，可以开始处理</small>'}
            </div>
        `;
    }
    
    // 根据配置状态更新按钮
    updateButtonStates();
}
