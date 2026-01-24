# 部署指南

## 📋 目录

1. [本地开发部署](#本地开发部署)
2. [生产环境部署](#生产环境部署)
3. [Docker部署](#docker部署)
4. [云服务器部署](#云服务器部署)
5. [Nginx配置](#nginx配置)
6. [常见问题](#常见问题)

---

## 本地开发部署

### Windows

```bash
# 1. 克隆或下载项目
cd PMIDBasedArticleSelector/3.1

# 2. 创建虚拟环境（推荐）
python -m venv venv
venv\Scripts\activate

# 3. 安装依赖
pip install -r requirements.txt

# 4. 启动服务
python run.py

# 或直接双击 start.bat
```

### Linux/Mac

```bash
# 1. 进入项目目录
cd PMIDBasedArticleSelector/3.1

# 2. 创建虚拟环境（推荐）
python3 -m venv venv
source venv/bin/activate

# 3. 安装依赖
pip3 install -r requirements.txt

# 4. 启动服务
python3 run.py

# 或使用启动脚本
chmod +x start.sh
./start.sh
```

访问 http://localhost:5000

---

## 生产环境部署

### 1. 准备服务器

**推荐配置**:
- Ubuntu 20.04 LTS 或更高版本
- 2核CPU
- 4GB内存
- 20GB存储空间

**安装依赖**:
```bash
# 更新系统
sudo apt update && sudo apt upgrade -y

# 安装Python和pip
sudo apt install python3 python3-pip python3-venv -y

# 安装其他依赖
sudo apt install git nginx supervisor -y
```

### 2. 部署应用

```bash
# 创建应用目录
sudo mkdir -p /var/www/pmid-selector
cd /var/www/pmid-selector

# 克隆代码（或上传文件）
git clone <your-repo-url> .
# 或
scp -r 3.1/* user@server:/var/www/pmid-selector/

# 创建虚拟环境
python3 -m venv venv
source venv/bin/activate

# 安装依赖
pip install -r requirements.txt

# 安装生产服务器
pip install gunicorn eventlet
```

### 3. 配置环境变量

```bash
# 创建.env文件
nano .env
```

添加以下内容：
```bash
SECRET_KEY=your-very-secret-key-change-this
FLASK_ENV=production
PUBMED_EMAIL=your-email@example.com
PUBMED_API_KEY=your-pubmed-api-key
TRANSLATOR_API_BASE=https://api.openai.com/v1
TRANSLATOR_API_KEY=your-translator-api-key
```

### 4. 使用Supervisor管理进程

创建Supervisor配置：
```bash
sudo nano /etc/supervisor/conf.d/pmid-selector.conf
```

添加以下内容：
```ini
[program:pmid-selector]
directory=/var/www/pmid-selector
command=/var/www/pmid-selector/venv/bin/gunicorn --worker-class eventlet -w 1 --bind 127.0.0.1:5000 run:app
user=www-data
autostart=true
autorestart=true
stopasgroup=true
killasgroup=true
stderr_logfile=/var/log/pmid-selector/error.log
stdout_logfile=/var/log/pmid-selector/access.log
environment=PATH="/var/www/pmid-selector/venv/bin"
```

创建日志目录：
```bash
sudo mkdir -p /var/log/pmid-selector
sudo chown www-data:www-data /var/log/pmid-selector
```

启动服务：
```bash
sudo supervisorctl reread
sudo supervisorctl update
sudo supervisorctl start pmid-selector
sudo supervisorctl status pmid-selector
```

### 5. 配置Nginx反向代理

创建Nginx配置：
```bash
sudo nano /etc/nginx/sites-available/pmid-selector
```

添加以下内容：
```nginx
server {
    listen 80;
    server_name your-domain.com;  # 修改为你的域名

    client_max_body_size 50M;

    location / {
        proxy_pass http://127.0.0.1:5000;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;

        # WebSocket支持
        proxy_http_version 1.1;
        proxy_set_header Upgrade $http_upgrade;
        proxy_set_header Connection "upgrade";
        proxy_read_timeout 86400;
    }

    # 静态文件缓存
    location /static {
        alias /var/www/pmid-selector/app/static;
        expires 30d;
        add_header Cache-Control "public, immutable";
    }
}
```

启用站点：
```bash
sudo ln -s /etc/nginx/sites-available/pmid-selector /etc/nginx/sites-enabled/
sudo nginx -t
sudo systemctl restart nginx
```

### 6. 配置HTTPS（推荐）

使用Let's Encrypt免费证书：

```bash
# 安装Certbot
sudo apt install certbot python3-certbot-nginx -y

# 获取证书
sudo certbot --nginx -d your-domain.com

# 自动续期
sudo certbot renew --dry-run
```

---

## Docker部署

### 方法1: Docker Compose（推荐）

```bash
# 1. 确保已安装Docker和Docker Compose
docker --version
docker-compose --version

# 2. 进入项目目录
cd 3.1

# 3. 构建并启动
docker-compose up -d

# 4. 查看日志
docker-compose logs -f

# 5. 停止服务
docker-compose down
```

### 方法2: 单独使用Docker

```bash
# 1. 构建镜像
docker build -t pmid-selector:latest .

# 2. 运行容器
docker run -d \
  --name pmid-selector \
  -p 5000:5000 \
  -v $(pwd)/instance:/app/instance \
  -e SECRET_KEY=your-secret-key \
  pmid-selector:latest

# 3. 查看日志
docker logs -f pmid-selector

# 4. 停止容器
docker stop pmid-selector
docker rm pmid-selector
```

### Docker环境变量

在docker-compose.yml中设置：
```yaml
environment:
  - SECRET_KEY=your-secret-key
  - PUBMED_EMAIL=your-email@example.com
  - PUBMED_API_KEY=your-api-key
  - TRANSLATOR_API_KEY=your-translator-key
```

---

## 云服务器部署

### 阿里云ECS

1. **购买ECS实例**
   - 选择Ubuntu 20.04
   - 2核4G配置
   - 开放80和443端口

2. **配置安全组**
   ```
   入方向规则:
   - 80/TCP (HTTP)
   - 443/TCP (HTTPS)
   - 22/TCP (SSH，限制IP)
   ```

3. **部署应用**
   - 按照"生产环境部署"步骤操作
   - 配置域名解析到ECS公网IP

### 腾讯云CVM

类似阿里云ECS的配置流程。

### AWS EC2

1. **启动实例**
   - AMI: Ubuntu Server 20.04 LTS
   - 实例类型: t2.small 或 t3.small
   - 配置安全组（开放80, 443端口）

2. **连接实例**
   ```bash
   ssh -i your-key.pem ubuntu@ec2-xx-xx-xx-xx.compute.amazonaws.com
   ```

3. **部署应用**
   - 按照"生产环境部署"步骤操作

### DigitalOcean Droplet

1. **创建Droplet**
   - 选择Ubuntu 20.04
   - Basic Plan: $12/月（2GB内存）

2. **部署应用**
   - 使用SSH连接
   - 按照"生产环境部署"步骤操作

---

## Nginx配置

### 完整的生产环境配置

```nginx
# /etc/nginx/sites-available/pmid-selector

# HTTP重定向到HTTPS
server {
    listen 80;
    server_name your-domain.com www.your-domain.com;
    return 301 https://$server_name$request_uri;
}

# HTTPS配置
server {
    listen 443 ssl http2;
    server_name your-domain.com www.your-domain.com;

    # SSL证书
    ssl_certificate /etc/letsencrypt/live/your-domain.com/fullchain.pem;
    ssl_certificate_key /etc/letsencrypt/live/your-domain.com/privkey.pem;
    ssl_protocols TLSv1.2 TLSv1.3;
    ssl_ciphers HIGH:!aNULL:!MD5;
    ssl_prefer_server_ciphers on;

    # 文件上传大小限制
    client_max_body_size 50M;

    # 日志
    access_log /var/log/nginx/pmid-selector-access.log;
    error_log /var/log/nginx/pmid-selector-error.log;

    # 主应用
    location / {
        proxy_pass http://127.0.0.1:5000;
        proxy_set_header Host $host;
        proxy_set_header X-Real-IP $remote_addr;
        proxy_set_header X-Forwarded-For $proxy_add_x_forwarded_for;
        proxy_set_header X-Forwarded-Proto $scheme;

        # WebSocket支持
        proxy_http_version 1.1;
        proxy_set_header Upgrade $http_upgrade;
        proxy_set_header Connection "upgrade";
        proxy_read_timeout 86400;
        proxy_buffering off;
    }

    # 静态文件
    location /static {
        alias /var/www/pmid-selector/app/static;
        expires 30d;
        add_header Cache-Control "public, immutable";
        access_log off;
    }

    # 安全头
    add_header X-Frame-Options "SAMEORIGIN" always;
    add_header X-Content-Type-Options "nosniff" always;
    add_header X-XSS-Protection "1; mode=block" always;
}
```

---

## 常见问题

### Q: 如何查看应用日志？

**Supervisor方式**:
```bash
sudo tail -f /var/log/pmid-selector/error.log
sudo tail -f /var/log/pmid-selector/access.log
```

**Docker方式**:
```bash
docker logs -f pmid-selector
```

### Q: 如何重启应用？

**Supervisor方式**:
```bash
sudo supervisorctl restart pmid-selector
```

**Docker方式**:
```bash
docker restart pmid-selector
```

### Q: 如何更新应用？

```bash
# 1. 拉取最新代码
cd /var/www/pmid-selector
git pull

# 2. 更新依赖
source venv/bin/activate
pip install -r requirements.txt

# 3. 重启服务
sudo supervisorctl restart pmid-selector
```

### Q: 端口被占用怎么办？

```bash
# 查看占用端口的进程
sudo lsof -i :5000

# 杀死进程
sudo kill -9 <PID>

# 或修改配置使用其他端口
```

### Q: 如何备份数据？

```bash
# 备份配置和任务数据
tar -czf backup-$(date +%Y%m%d).tar.gz \
  ~/.pmid_selector_web_config.json \
  ~/.pmid_selector_tasks.json \
  instance/uploads/

# 恢复
tar -xzf backup-20250124.tar.gz
```

### Q: 性能优化建议？

1. **使用Redis缓存**
   ```bash
   sudo apt install redis-server
   pip install redis
   ```

2. **增加Gunicorn workers**
   ```bash
   gunicorn --worker-class eventlet -w 4 --bind 127.0.0.1:5000 run:app
   ```

3. **启用Nginx缓存**
   ```nginx
   proxy_cache_path /var/cache/nginx levels=1:2 keys_zone=my_cache:10m;
   ```

4. **使用CDN加速静态资源**

---

## 监控和维护

### 系统监控

```bash
# 安装htop
sudo apt install htop

# 查看系统资源
htop

# 查看磁盘使用
df -h

# 查看内存使用
free -h
```

### 应用监控

推荐使用：
- **Sentry**: 错误追踪
- **Prometheus + Grafana**: 性能监控
- **Uptime Robot**: 可用性监控

### 定期维护

```bash
# 清理旧的上传文件（保留30天）
find /var/www/pmid-selector/instance/uploads -mtime +30 -delete

# 清理日志（保留7天）
find /var/log/pmid-selector -name "*.log" -mtime +7 -delete

# 更新系统
sudo apt update && sudo apt upgrade -y
```

---

## 安全建议

1. **使用强密码和密钥**
2. **定期更新系统和依赖**
3. **配置防火墙**
   ```bash
   sudo ufw allow 22/tcp
   sudo ufw allow 80/tcp
   sudo ufw allow 443/tcp
   sudo ufw enable
   ```
4. **限制SSH访问**
5. **定期备份数据**
6. **使用HTTPS**
7. **配置速率限制**

---

## 技术支持

如有问题，请：
1. 查看日志文件
2. 检查配置文件
3. 在GitHub提交Issue
4. 查阅完整文档

祝部署顺利！ 🚀
