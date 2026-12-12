const $ = id => document.getElementById(id)
const project = new URLSearchParams(location.search).get('project') || '默认课题'
const url = path => path + '?project=' + encodeURIComponent(project)
const states = ['待筛','纳入','待定','排除']
let model, papers = [], selected=new URLSearchParams(location.search).get('pmid'), tab = '全部', changes = [], busy = false
const drafts = new Map()
const queueId=Number(new URLSearchParams(location.search).get('queue'))
let queueRank
function add(parent, tag, label, cls='') {
  const el = document.createElement(tag)
  el.textContent = label
  el.className = cls
  parent.append(el)
  return el
}
function button(parent, label, fn, cls) {
  const el = add(parent,'button',label,cls)
  el.onclick = fn
  return el
}
async function api(path, data) {
  const res = await fetch(url(path), data ? {method:'POST', headers:{'Content-Type':'application/json'}, body:JSON.stringify(data)} : {})
  const result = await res.json().catch(()=>({}))
  if (!res.ok) throw Error(result.error || '请求失败，请检查输入和本地服务')
  return result
}
async function task(fn) {
  if (busy) return
  busy = true
  $('message').textContent = '处理中…'
  document.querySelector('main').inert = true
  try {
    const msg = await fn()
    await load()
    $('message').textContent = msg || ''
  } catch(e) { $('message').textContent = e.message }
  finally { busy = false; document.querySelector('main').inert = false }
}
function modeHint(){
  const ids = $('mode').value === 'PMID'
  $('query').placeholder = ids ? '粘贴 PMID 或 PubMed 链接，逗号、空格或换行分隔' : '输入 PubMed 检索式，例如 sleep[Title] AND memory[Title]'
  $('hint').textContent = ids ? '每批最多 500 个 PMID，课题内自动去重' : '按发表日期取前 500 条，完整命中数见导入历史'
}
$('mode').onchange = modeHint
$('example').onclick = ()=> $('query').value = $('mode').value === 'PMID' ? '31452104, 31437182' : 'sleep[Title] AND memory[Title]'
$('research').href = url('/static/research.html')
$('export').href = url('/export')
$('create').onclick = ()=>{
  const name = prompt('课题名称，首次导入后保存')?.trim()
  if(name && name.length<=80) location.href='/?project='+encodeURIComponent(name)
}
$('projects').onchange = e=>location.href='/?project='+encodeURIComponent(e.target.value)
$('importer').onsubmit = e=>{
  e.preventDefault()
  task(async()=>{
    const result = await api('/import',{mode:$('mode').value,query:$('query').value})
    tab='全部'; selected=null; $('filter').value=''
    return '本批新增 '+result.added+' 篇'
  })
}
async function load() {
  const data = await api('/state')
  model = data.model
  papers = data.papers
  if(queueId){
    if(!queueRank){
      const snapshot=await api('/research/jobs/'+queueId)
      queueRank=new Map(snapshot.result.graph.queue.map((q,i)=>[q.pmid,i]))
      $('research').href+='&job='+queueId
      $('research').textContent='按队列 #'+queueId+' 筛选 · 返回研究工作流 ↗'
    }
    papers.sort((a,b)=>(queueRank.get(a.pmid)??Infinity)-(queueRank.get(b.pmid)??Infinity))
  }
  $('projects').replaceChildren()
  for(const name of new Set([project,...data.projects])) add($('projects'),'option',name)
  changes = data.runs[0]?.changed.split(' ') || []
  $('runs').replaceChildren()
  $('runs').previousElementSibling.textContent = '导入历史 · '+data.runs.length+' 批'
  for(const [i,r] of data.runs.entries()) {
    const line = add($('runs'),'p','')
    button(line,'复用',()=>{ $('mode').value=r.mode; modeHint(); $('query').value=r.query })
    const n = r.ids ? r.ids.split(' ').length : 0
    const summary = r.mode+' · '+(r.mode==='PMID'?'输入':'命中')+r.total+(r.mode==='PubMed'&&r.total>n?'（仅部分导入，请缩小检索范围）':'')+' · 请求 '+n+' · 新增 '+r.added+
      (r.missing?' · 未返回或不支持 '+r.missing:'')+(r.changed?' · 已变化 '+r.changed:'')
    add(line,'span',new Date(r.stamp).toLocaleString()+'　'+summary+'　'+r.query)
    if(!i) $('runs').previousElementSibling.textContent += '　最近 '+summary
  }
  render()
}
function matches(p,t) {
  if(t==='全部') return true
  if(t==='出版提示') return !!p.flags
  if(t==='本批变化') return changes.includes(p.pmid)
  return t===p.decision
}
function render() {
  const q = $('filter').value.toLowerCase().trim()
  const found = papers.filter(p=>[p.pmid,p.title,p.abstract,p.journal,p.types,p.note,p.doi].join(' ').toLowerCase().includes(q))
  $('tabs').replaceChildren()
  for(const t of ['全部',...states,'出版提示','本批变化']){
    button($('tabs'),t+' '+found.filter(p=>matches(p,t)).length,()=>{tab=t;render()},t===tab?'active':'')
  }
  const visible = found.filter(p=>matches(p,tab))
  const p = visible.find(x=>x.pmid===selected) || visible[0]
  selected = p?.pmid
  const list = $('list'), panel = $('paper')
  list.replaceChildren(); panel.replaceChildren()
  for(const x of visible){
    const b = button(list,'',()=>{selected=x.pmid;render()},x===p?'active':'')
    add(b,'small',x.decision+'　'+x.year+'　PMID '+x.pmid)
    add(b,'b',x.title || '无标题')
    add(b,'small',x.journal)
    if(x.flags) add(b,'div',x.flags,'alert')
  }
  if(!p){
    add(panel,'h2',papers.length?'当前条件下没有文献':'开始第一轮筛选')
    add(panel,'p',papers.length?'切换筛选状态或清空搜索词。':'在上方粘贴 PMID，或切换到 PubMed 检索。导入后可逐篇阅读摘要、记录决定和导出筛选历史。')
    return
  }
  const link=add(panel,'a','PMID '+p.pmid+' ↗')
  link.href='https://pubmed.ncbi.nlm.nih.gov/'+p.pmid+'/'; link.target='_blank'
  add(panel,'h2',p.title || '无标题')
  add(panel,'div',[p.journal,p.year,p.doi].filter(Boolean).join(' · '))
  add(panel,'small',p.types)
  if(p.flags) add(panel,'p',p.flags+'　请核对 PubMed 原文记录','alert')
  if(p.doi) button(add(panel,'div','','actions'),p.cites==null?'查询 Crossref 被引数':'被引 '+p.cites+' · '+p.cited_at.slice(0,10)+' · 刷新',()=>task(async()=>{await api('/cite/'+p.pmid,{})}))
  add(panel,'p',p.abstract || 'PubMed 未提供摘要').id='abstract'
  const tools = add(panel,'div','','actions')
  if(model) {
    for(const lang of ['zh','en']) {
      button(tools,lang==='zh'?'译为中文':'译为英文',()=>task(async()=>{
        await api('/translate/'+p.pmid+'/'+lang,{})
      }))
    }
    add(tools,'small','将标题与摘要发送至 '+model)
  } else add(tools,'small','翻译未启用 · 配置 REVIEW_MODEL 后可用')
  for(const lang of ['zh','en']) if(p[lang]){
    const section=add(panel,'details','')
    add(section,'summary',lang==='zh'?'中文机译 · 请核对原文':'英文机译 · 请核对原文')
    add(section,'div',p[lang]).style.whiteSpace='pre-line'
    section.open=true
  }
  const note = add(panel,'textarea','')
  note.style.marginTop='12px'
  note.placeholder='筛选理由或备注（排除时必填）'; note.maxLength=1000
  note.value=drafts.get(p.pmid) ?? p.note
  note.oninput=()=>drafts.set(p.pmid,note.value)
  const actions = add(panel,'div','','actions')
  for(const decision of ['纳入','待定','排除','待筛']){
    button(actions,decision===p.decision?'✓ '+decision:decision,()=>task(async()=>{
      await api('/decision/'+p.pmid,{decision,note:note.value})
      drafts.delete(p.pmid)
      selected=visible.slice(visible.indexOf(p)+1).find(x=>x.decision==='待筛')?.pmid || p.pmid
      return 'PMID '+p.pmid+' 已保存为「'+decision+'」'
    }),decision==='纳入'?'primary':'')
  }
  add(actions,'small','点击状态保存备注')
}
$('filter').oninput=render
window.onbeforeunload=e=>{if(drafts.size){e.preventDefault();e.returnValue=true}}
modeHint()
task(async()=>{})
