try:
    import openai
    
    def translator(text):
        """
        使用 OpenAI API 进行翻译，将英文文本翻译为中文。
        """
        if not hasattr(translator, 'api_key') or not translator.api_key:
            return "Translation Skipped (No API Key)"
        
        # 如果API key是测试key，跳过翻译
        if translator.api_key.startswith('test_'):
            return "Translation Skipped (Test API Key)"
        
        try:
            # 优先使用新版本API (1.x)
            try:
                from openai import OpenAI
                
                # 构建客户端参数
                client_kwargs = {'api_key': translator.api_key}
                
                # 如果设置了API Base URL，使用它
                if hasattr(translator, 'api_base') and translator.api_base and translator.api_base.strip():
                    client_kwargs['base_url'] = translator.api_base.strip()
                    print(f"使用自定义API Base URL: {translator.api_base}")
                
                client = OpenAI(**client_kwargs)
                
                response = client.chat.completions.create(
                    model=getattr(translator, 'model', 'gpt-3.5-turbo'),
                    messages=[
                        {"role": "system", "content": "你是专业学术翻译，请准确翻译下面的英文文本为中文，保留专有名词、技术术语和公式。"},
                        {"role": "user", "content": text}
                    ],
                    temperature=0.1,
                    max_tokens=4096,
                    timeout=30
                )
                translated_text = response.choices[0].message.content.strip()
                
            except (ImportError, AttributeError):
                # 回退到旧版本API (0.x)
                openai.api_key = translator.api_key
                
                # 如果设置了API Base URL，使用它
                if hasattr(translator, 'api_base') and translator.api_base and translator.api_base.strip():
                    openai.api_base = translator.api_base.strip()
                    print(f"使用自定义API Base URL (旧版): {translator.api_base}")
                
                response = openai.ChatCompletion.create(
                    model=getattr(translator, 'model', 'gpt-3.5-turbo'),
                    messages=[
                        {"role": "system", "content": "你是专业学术翻译，请准确翻译下面的英文文本为中文，保留专有名词、技术术语和公式。"},
                        {"role": "user", "content": text}
                    ],
                    temperature=0.1,
                    max_tokens=4096,
                    timeout=30
                )
                translated_text = response.choices[0].message['content'].strip()
                
        except Exception as e:
            print(f"OpenAI 翻译错误: {e}")
            translated_text = "Translation Error"
        
        return translated_text

except ImportError:
    def translator(text):
        """
        翻译功能不可用（OpenAI库未安装）
        """
        return "Translation Unavailable (OpenAI not installed)"

# 设置默认属性
translator.api_key = ""
translator.api_base = ""
translator.model = "gpt-3.5-turbo"