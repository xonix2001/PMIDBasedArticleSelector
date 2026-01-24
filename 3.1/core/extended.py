#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
扩展的PubMed数据处理器
包含摘要获取、翻译和更详细的信息处理功能
"""

import os
import time
import pandas as pd
import openpyxl
from datetime import datetime
from concurrent.futures import ThreadPoolExecutor, as_completed
from Bio import Entrez
from base import PubMedDataProcessorBase
from translator import translator

class PubMedDataProcessorExtended(PubMedDataProcessorBase):
    """扩展的PubMed数据处理器"""
    
    def __init__(self, email, api_key, progress_callback=None):
        """
        初始化扩展处理器
        
        Args:
            email: PubMed API邮箱
            api_key: PubMed API密钥
            progress_callback: 进度回调函数，接收(current, total, message)参数
        """
        super().__init__(email, api_key)
        self.progress_callback = progress_callback
    
    def fetch_abstract_info(self, pmid):
        """获取摘要信息"""
        try:
            handle = Entrez.efetch(db="pubmed", id=str(pmid), retmode="xml")
            records = Entrez.read(handle)
            handle.close()
            
            article = records['PubmedArticle'][0]
            abstract = article['MedlineCitation']['Article']\
                              .get('Abstract', {})\
                              .get('AbstractText', [])
            
            if abstract:
                # 处理多段摘要
                if isinstance(abstract, list):
                    return " ".join([str(part) for part in abstract])
                else:
                    return str(abstract)
            else:
                return "No abstract available"
                
        except Exception as e:
            print(f"[ERROR] PMID {pmid} 获取摘要失败: {e}")
            return "No abstract available"
    
    def fetch_and_process_pmid_extended(self, pmid):
        """获取并处理单个PMID的扩展信息"""
        try:
            # 获取基础信息
            title, pub_date, journal, doi = self.fetch_pubmed_info(pmid)
            
            # 翻译标题
            title_cn = translator(title) if title else "Translation Error"
            
            # 获取摘要
            abstract = self.fetch_abstract_info(pmid)
            
            # 翻译摘要（如果有摘要且不是错误信息）
            if abstract and abstract != "No abstract available":
                abstract_cn = translator(abstract)
            else:
                abstract_cn = "无摘要"
            
            # 获取引用次数
            citation_count = self.fetch_citation_count(doi) if doi else "No Citation Data"
            
            # 生成PubMed URL
            url = f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/"
            
            return {
                "PMID": pmid,
                "Title": title,
                "Title_CN": title_cn,
                "Year": pub_date,
                "Journal": journal,
                "Crossref-Cites": citation_count,
                "Abstract": abstract,
                "Abstract_CN": abstract_cn,
                "URL": url
            }
            
        except Exception as e:
            print(f"[ERROR] PMID {pmid} 处理失败: {e}")
            return None
    
    def process_data_extended(self, input_file_path, output_file_path=None):
        """处理扩展数据"""
        # 读取PMID列表
        with open(input_file_path, 'r', encoding='utf-8') as f:
            pmid_list = [line.strip() for line in f if line.strip()]
        
        total = len(pmid_list)
        print(f"开始处理 {total} 条 PMID 的扩展信息...")
        
        start_time = time.time()
        completed = 0
        
        # 初始化数据结构
        data = {
            "PMID": [],
            "Title": [],
            "Title_CN": [],
            "Year": [],
            "Journal": [],
            "Crossref-Cites": [],
            "Abstract": [],
            "Abstract_CN": [],
            "URL": []
        }
        
        # 使用线程池处理
        with ThreadPoolExecutor(max_workers=10) as executor:  # 减少并发数以避免API限制
            future_to_pmid = {
                executor.submit(self.fetch_and_process_pmid_extended, pmid): pmid 
                for pmid in pmid_list
            }
            
            for future in as_completed(future_to_pmid):
                pmid = future_to_pmid[future]
                try:
                    result = future.result()
                    if result:
                        for key, value in result.items():
                            data[key].append(value)
                    else:
                        # 处理失败的情况，添加空数据
                        for key in data.keys():
                            if key == "PMID":
                                data[key].append(pmid)
                            else:
                                data[key].append("Processing Error")
                
                except Exception as e:
                    print(f"[ERROR] PMID {pmid} 处理线程异常: {e}")
                    # 添加错误数据
                    for key in data.keys():
                        if key == "PMID":
                            data[key].append(pmid)
                        else:
                            data[key].append("Processing Error")
                
                # 更新进度
                completed += 1
                elapsed = time.time() - start_time
                avg_per_item = elapsed / completed
                remaining = total - completed
                eta_seconds = avg_per_item * remaining
                
                progress_message = f"已处理 {completed}/{total} 条PMID，预计剩余 {int(eta_seconds)}秒"
                print(f"[{datetime.now().strftime('%H:%M:%S')}] {progress_message}")
                
                # 调用进度回调
                if self.progress_callback:
                    progress_percentage = int((completed / total) * 100)
                    self.progress_callback(completed, total, progress_message, progress_percentage)
                
                # API调用间隔
                time.sleep(0.1)  # 100ms间隔避免API限制
        
        # 创建DataFrame并排序
        df = pd.DataFrame(data)
        df.sort_values(by=['Year', 'Crossref-Cites'], ascending=[False, False], inplace=True)
        
        # 生成输出文件路径
        if output_file_path:
            excel_path = output_file_path
        else:
            excel_filename = f"ExtendedInfo_{datetime.now().strftime('%Y%m%d_%H%M%S')}.xlsx"
            excel_path = os.path.join(os.path.dirname(input_file_path), excel_filename)
        
        # 保存到Excel
        df.to_excel(excel_path, index=False, engine='openpyxl')
        
        # 格式化Excel
        workbook = openpyxl.load_workbook(excel_path)
        sheet = workbook.active
        self.format_excel_extended(sheet)
        self.add_hyperlink_to_URL(sheet, url_column_index=9)  # URL列是第9列
        workbook.save(excel_path)
        
        print(f"扩展信息处理完成，已保存至 {excel_path}")
        return excel_path
    
    def format_excel_extended(self, worksheet):
        """格式化扩展Excel文件"""
        from openpyxl.styles import Alignment, Font
        from openpyxl.utils import get_column_letter
        
        # 设置标题行格式
        for cell in worksheet[1]:
            cell.alignment = Alignment(horizontal='center', vertical='center')
            cell.font = Font(bold=True)
        
        # 设置列宽和对齐方式
        column_widths = {
            1: 15,   # PMID
            2: 60,   # Title
            3: 60,   # Title_CN
            4: 10,   # Year
            5: 30,   # Journal
            6: 15,   # Crossref-Cites
            7: 80,   # Abstract
            8: 80,   # Abstract_CN
            9: 40    # URL
        }
        
        for col_num, width in column_widths.items():
            col_letter = get_column_letter(col_num)
            worksheet.column_dimensions[col_letter].width = width
            
            # 设置对齐方式
            for row in range(2, worksheet.max_row + 1):
                cell = worksheet.cell(row=row, column=col_num)
                if col_num in [1, 4, 6]:  # PMID, Year, Citations - 居中
                    cell.alignment = Alignment(horizontal='center', vertical='center')
                else:  # 其他列 - 左对齐，自动换行
                    cell.alignment = Alignment(horizontal='left', vertical='center', wrap_text=True)
    
    def run(self, input_file_path, output_file_path=None):
        """运行扩展处理"""
        if not input_file_path:
            print("未提供输入文件路径。")
            return None
        
        return self.process_data_extended(input_file_path, output_file_path)

if __name__ == "__main__":
    # 测试代码
    email = ""
    api_key = ""
    processor = PubMedDataProcessorExtended(email, api_key)
    processor.run(input_file_path="", output_file_path="")