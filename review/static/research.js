const $=id=>document.getElementById(id)
const params=new URLSearchParams(location.search)
const project=params.get('project')||'默认课题'
const url=path=>path+'?project='+encodeURIComponent(project)
let watch,job,view='综述',timer,model
$('name').textContent=project
$('back').href=url('/')
function el(parent,tag,text,cls=''){
  const node=document.createElement(tag)
  node.textContent=text
  node.className=cls
  parent.append(node)
  return node
}
function link(parent,id,title){
  const a=el(parent,'a',title||'PMID '+id)
  a.href='https://pubmed.ncbi.nlm.nih.gov/'+id+'/'
  a.target='_blank'
  a.rel='noreferrer'
  return a
}
async function api(path,body){
  const res=await fetch(url(path),body?{method:'POST',headers:{'Content-Type':'application/json'},body:JSON.stringify(body)}:{})
  if(!res.ok)throw Error((await res.json().catch(()=>({}))).error||'请求失败')
  return res.json()
}
async function run(fn){
  try{await fn()}catch(e){$('status').textContent=e.message}
}
function spec(ai){
  return {ai,question:$('question').value,query:$('query').value,limit:Number($('limit').value)}
}
async function submit(ai){
  if(ai&&!$('question').value.trim())throw Error('请先填写研究问题')
  const r=await api('/research/jobs',spec(ai))
  await refresh(r.id)
}
$('map').onclick=()=>run(()=>submit(false))
$('generate').onclick=()=>run(()=>submit(true))
$('watch').onclick=()=>run(async()=>{
  const body={...spec(false),enabled:!watch}
  await api('/research/watch',body)
  await refresh(job?.id)
})
$('versions').onchange=()=>run(()=>refresh(Number($('versions').value),true))
async function refresh(id,fill=false){
  clearTimeout(timer)
  const data=await api('/research/jobs')
  model=data.model;watch=data.watch
  $('model').textContent=model?'生成时会将研究问题与选中的标题、摘要发送至 '+model+'。综述为待复核草稿。':'当前未启用模型，仍可生成图谱和初筛队列。'
  $('watch').textContent=watch?'停止监测':'每日监测'
  $('schedule').textContent=watch?'下次 '+new Date(watch.due*1000).toLocaleString()+' · '+watch.spec.query:'每天刷新检索并标记待复核结论，不调用模型。'
  $('versions').replaceChildren()
  for(const x of data.jobs)el($('versions'),'option','#'+x.id+' · '+(x.spec.ai?'综述':'图谱')+' · '+new Date(x.created).toLocaleString()+' · '+x.status).value=x.id
  const busy=data.jobs.some(x=>['queued','running'].includes(x.status))
  $('map').disabled=busy
  $('generate').disabled=busy||!model
  if(!data.jobs.length){
    $('status').textContent='先更新图谱，或填写研究问题直接生成综述。'
    return
  }
  id=id||data.jobs[0].id
  $('versions').value=id
  job=await api('/research/jobs/'+id)
  if(fill)for(const k of ['question','query','limit'])$(k).value=job.spec[k]
  $('report').hidden=!job.result
  $('status').textContent=job.error||(job.stale?'当前课题已变化，下方为历史快照。':busy?'任务处理中，可以离开此页面。':'')
  if(busy)timer=setTimeout(()=>run(()=>refresh(id)),2500)
  if(!job.result)return
  const d=job.result
  $('download').href=url('/research/jobs/'+id)
  $('stats').replaceChildren()
  for(const [name,n] of [['课题文献',d.graph.nodes.length],['新增',d.added.length],['元数据或决定变化',d.changed.length],['待复核结论',d.alerts.length]]){
    el(el($('stats'),'div',name),'b',n)
  }
  view=d.claims?'综述':d.alerts.length?'复核':'脉络'
  render()
}
function render(){
  const d=job.result,g=d.graph,box=$('content')
  box.replaceChildren()
  $('tabs').replaceChildren()
  for(const name of ['综述','脉络','主动学习','复核']){
    const b=el($('tabs'),'button',name,view===name?'active':'')
    b.onclick=()=>{view=name;render()}
  }
  if(d.retrieval){
    const r=d.retrieval
    el(box,'small','PubMed 命中 '+r.total+' · 请求 '+r.requested+' · 未返回 '+r.missing.length+(r.total>r.requested?' · 仅覆盖部分结果':''),r.missing.length||r.total>r.requested?'alert':'')
  }
  const nodes=new Map(g.nodes.map(n=>[n.pmid,n]))
  if(view==='综述'){
    if(!d.claims)return el(box,'p','这次只生成了图谱。选择历史综述或点击「生成 AI 综述」。')
    el(box,'h2',job.spec.question)
    el(box,'small',d.model+' · 可用摘要 '+d.eligible+' 篇 · 送审 '+d.sample.length+' 篇 · 引用 '+new Set(Object.values(d.evidence).map(e=>e.pmid)).size+' 篇'+(d.reused?' · 复用 #'+d.reused:''))
    el(box,'p','仅基于本轮抽样摘要。原句位置已核对，结论的含义与适用范围仍需复核。','alert')
    if(!d.claims.length)el(box,'p','本次没有生成可定位的结论。')
    for(const claim of d.claims){
      const row=el(box,'article','')
      el(row,'b',claim.kind)
      el(row,'p',claim.text)
      for(const ref of claim.refs){
        const e=d.evidence[ref],section=el(row,'details','')
        el(section,'summary','PMID '+e.pmid+' · 摘要第 '+e.paragraph+' 段 · '+e.title)
        const quote=el(section,'blockquote',e.context.slice(0,e.start))
        el(quote,'mark',e.quote)
        quote.append(e.context.slice(e.end))
        link(section,e.pmid,'核对 PubMed ↗')
      }
    }
  }else if(view==='主动学习'){
    el(box,'h2',g.trained?'基于本课题已筛结果排序':'冷启动 · 问题匹配和主题探索')
    el(box,'p','纳入和排除各至少 2 篇后启用偏好模型。每次更新图谱时重新训练，分数只用于排序。')
    for(const q of g.queue){
      const row=el(box,'article','')
      el(row,'small',q.reason+' · '+nodes.get(q.pmid).year+'　')
      const a=el(row,'a',nodes.get(q.pmid).title)
      a.href=url('/')+'&pmid='+q.pmid+'&queue='+job.id
    }
  }else if(view==='复核'){
    el(box,'h2','证据更新')
    if(d.baseline)el(box,'button','查看基准版本 #'+d.baseline).onclick=()=>run(()=>refresh(d.baseline,true))
    if(!d.alerts.length)el(box,'p','没有触发来源变更或关联新文献的提示。未触发也不能排除存在新证据。')
    for(const a of d.alerts){
      const row=el(box,'article',a.text)
      for(const k of a.missing||[])link(el(row,'div','原证据未返回，请核实 · ','alert'),k)
      for(const k of a.changed)link(el(row,'div','来源或筛选决定已变 · '),k)
      for(const k of a.related)link(el(row,'div','新增引用或相似文献 · '),k,nodes.get(k).title)
    }
    if(d.previous)for(const k of [...d.changed,...d.added])link(el(box,'p',k+' · '),k,nodes.get(k).title)
  }else graph(box,g,nodes)
}
function graph(box,g,nodes){
  el(box,'h2','研究脉络')
  el(box,'small','横轴按年份从左到右，纵轴为主题。实线代表课题内引用，虚线代表文本相似。点击节点查看关联文献。')
  const wrap=el(box,'div','','plot')
  const svg=document.createElementNS('http://www.w3.org/2000/svg','svg')
  wrap.append(svg)
  const height=g.topics.length*52+58
  svg.setAttribute('viewBox','0 0 980 '+height)
  function draw(tag,attrs,text=''){
    const n=document.createElementNS(svg.namespaceURI,tag)
    for(const k in attrs)n.setAttribute(k,attrs[k])
    n.textContent=text;svg.append(n);return n
  }
  const years=[...new Set(g.nodes.map(n=>n.year||'未知'))]
  const pos={},seen={}
  g.topics.forEach((t,i)=>draw('text',{x:10,y:54+i*52,fill:'#395d58','font-size':15},(i+1)+' · '+t.split(' · ').slice(0,2).join(' · ').slice(0,25)))
  const width=730/years.length
  years.forEach((y,i)=>{if(i%Math.ceil(years.length/12)===0)draw('text',{x:225+(i+.5)*width,y:20,'text-anchor':'middle'},y)})
  for(const n of g.nodes){
    const year=n.year||'未知',key=n.topic+'-'+year
    const i=seen[key]||0;seen[key]=i+1
    pos[n.pmid]=[225+width*(years.indexOf(year)+.5+(i?((i*.618)%1-.5)*.94:0)),49+n.topic*52+(i?((i*.37)%1-.5)*35:0)]
  }
  for(const e of g.edges){
    const [x1,y1]=pos[e.source],[x2,y2]=pos[e.target]
    draw('line',{x1,y1,x2,y2,stroke:e.kind==='citation'?'#218471':'#9fb5ac','stroke-dasharray':e.kind==='citation'?'none':'4 4',opacity:.55})
  }
  const contrasts=job.result.contrasts||job.result.claims?.filter(c=>c.kind==='分歧').map(c=>({pmids:[...new Set(c.refs.map(ref=>job.result.evidence[ref].pmid))]}))||[]
  for(const c of contrasts){
    for(const id of c.pmids){
      const [cx,cy]=pos[id]
      draw('circle',{cx,cy,r:11,fill:'none',class:'contrast','pointer-events':'none'})
    }
  }
  if(contrasts.length)el(box,'small','橙色外圈标记参与结果差异讨论的文章，详见综述。')
  const focus=el(box,'div','','');focus.id='focus'
  function select(n){
    focus.replaceChildren()
    link(focus,n.pmid,n.title)
    el(focus,'small',n.year+' · '+g.topics[n.topic]+' · '+n.flags)
    for(const e of g.edges.filter(e=>e.source===n.pmid||e.target===n.pmid)){
      const other=e.source===n.pmid?e.target:e.source
      link(focus,other,(e.kind==='similarity'?'相似':other===e.target?'引用':'被引')+' · '+nodes.get(other).title)
    }
  }
  for(const n of g.nodes){
    const [cx,cy]=pos[n.pmid]
    const c=draw('circle',{cx,cy,r:5+Math.min(5,n.inbound),fill:['#147567','#ab6416','#5f67ad','#3781a3'][n.topic%4]})
    c.onclick=()=>select(n)
    const tooltip=document.createElementNS(svg.namespaceURI,'title')
    tooltip.textContent=n.title
    c.append(tooltip)
  }
  if(g.nodes.length)select(g.nodes[0])
  el(box,'h2','共同参考文献')
  el(box,'small','按本课题中引用它的论文数排列，仅统计 PubMed 提供的参考 PMID。高频条目可作为追溯起点。')
  for(const f of g.foundations)link(el(box,'div',f.count+' 篇引用 · '),f.pmid,nodes.get(f.pmid)?.title)
  for(const [i,t] of g.topics.entries()){
    const section=el(box,'details','')
    el(section,'summary',(i+1)+' · '+t)
    for(const n of g.nodes.filter(n=>n.topic===i)){
      const b=el(el(section,'p',n.year+'　'),'button',n.title)
      b.onclick=()=>{select(n);focus.scrollIntoView()}
    }
  }
}
run(()=>refresh(Number(params.get('job')),true))
