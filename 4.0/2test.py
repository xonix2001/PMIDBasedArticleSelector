from curl_cffi import requests
from bs4 import BeautifulSoup
import os
import time

def download_turbo_annas_v2(doi, output_folder="./paper", proxy="http://127.0.0.1:7890"):
    if not os.path.exists(output_folder):
        os.makedirs(output_folder)

    clean_doi = doi.replace("https://doi.org/", "").strip()
    safe_filename = clean_doi.replace('/', '_')
    save_path = f"{output_folder}/{safe_filename}.pdf"
    
    if os.path.exists(save_path):
        print(f"[skip] 文件已存在: {safe_filename}.pdf")
        return True

    # 1. 域名策略：优先使用你浏览器能访问的中文镜像
    mirrors = [
        "https://zh.annas-archive.li", 
        "https://annas-archive.li",
        "https://annas-archive.org"
    ]
    
    # 2. 增强配置：关闭 verify 防止 TLS 报错，使用 chrome120 指纹
    proxies = {"http": proxy, "https": proxy} if proxy else None

    print(f"[*] [Turbo V2] 正在获取: {clean_doi}")

    for base_url in mirrors:
        try:
            target_url = f"{base_url}/scidb/{clean_doi}"
            print(f"   -> 访问: {target_url}")
            
            # 关键修改：verify=False 解决 TLS Error，impersonate="chrome120" 提升通过率
            resp = requests.get(
                target_url, 
                impersonate="chrome120", 
                proxies=proxies, 
                timeout=30,
                verify=False 
            )
            
            if resp.status_code == 404:
                print("      [!] 404: 档案库中未找到此 DOI。")
                return False
            
            if resp.status_code == 403:
                print("      [!] 403 Forbidden: 即使是脚本也被拦截了，尝试下一个镜像...")
                continue
                
            if resp.status_code != 200:
                print(f"      [!] 状态码 {resp.status_code}，跳过。")
                continue

            # 3. 精准解析 (基于你提供的 HTML)
            soup = BeautifulSoup(resp.text, 'html.parser')
            
            # 策略：寻找文本为 "下载" 的链接，或者包含 .pdf 的第三方链接
            download_url = None
            
            # 方法 A: 找文本包含 "下载" 的 <a> 标签 (针对中文镜像)
            # 在 HTML 里它长这样: <li>- <a href="...">下载</a></li>
            for a in soup.find_all('a'):
                if a.get_text() and "下载" in a.get_text():
                    download_url = a.get('href')
                    print("      [+] 找到 '下载' 按钮链接")
                    break
            
            # 方法 B: 如果 A 失败，找 partner server 的特征链接 (通常由很长的随机字符组成)
            if not download_url:
                for a in soup.select('ul li a'):
                    href = a.get('href', '')
                    # 排除掉指向 scihub, doi.org 或 md5 详情页的链接
                    if 'scihub' not in href and 'doi.org' not in href and '/md5/' not in href and href.startswith('http'):
                        download_url = href
                        print("      [+] 找到疑似下载链接")
                        break

            if download_url:
                print(f"      [->] 开始下载内容...")
                # 下载流
                file_resp = requests.get(
                    download_url, 
                    impersonate="chrome120", 
                    proxies=proxies, 
                    timeout=120,
                    verify=False
                )
                
                # 校验 PDF 头 (防止下载到报错页面)
                if file_resp.status_code == 200 and file_resp.content.startswith(b'%PDF'):
                    with open(save_path, "wb") as f:
                        f.write(file_resp.content)
                    print(f"      [√] 成功保存: {save_path}")
                    return True
                else:
                    print(f"      [!] 下载失败，文件似乎不是 PDF (大小: {len(file_resp.content)} bytes)")
            else:
                print("      [!] 页面加载成功，但未解析到下载链接 (可能需要验证码)。")

        except Exception as e:
            print(f"   [!] 镜像 {base_url} 异常: {e}")
            
    print(f"[X] 所有尝试均失败: {doi}")
    return False

# 测试代码
if __name__ == "__main__":
    # 使用你文件里的那个 DOI 进行测试
    doi = "10.1038/s41586-020-2649-2" 
    download_turbo_annas_v2(doi, proxy="http://127.0.0.1:7890")