'use strict';
(() => {
 const data=JSON.parse(document.getElementById('report-data').textContent),t=data.tables;
 const candidates=t.pmhc_candidates||[],origins=t.origins||[],events=t.events||[],links=t.candidate_origin_links||[],eventLinks=t.origin_event_links||[],predictions=t.pmhc_predictions||[];
 const review=new NeoCandidateReview.Store(data.metadata.privacy==='private'?data.review:null);
 const byId=new Map(origins.map(o=>[o.origin_id,o])),byEvent=new Map(events.map(e=>[e.event_ref,e]));
 const $=id=>document.getElementById(id),text=v=>v===null||v===undefined?'Not supplied':v===''?'Empty string supplied':typeof v==='object'?JSON.stringify(v):String(v);
 const el=(tag,value)=>{const n=document.createElement(tag);if(value!==undefined)n.textContent=text(value);return n;};
 const pre=v=>{const n=el('pre',JSON.stringify(v,null,2));n.tabIndex=0;return n;};
 function table(parent,columns,records){const wrap=el('div');wrap.className='table-wrap';wrap.tabIndex=0;const tb=el('table'),head=el('tr');for(const c of columns)head.append(el('th',c));const thead=el('thead');thead.append(head);tb.append(thead);const body=el('tbody');for(const row of records){const tr=el('tr');for(const c of columns)tr.append(el('td',row[c]));body.append(tr);}tb.append(body);wrap.append(tb);parent.replaceChildren(wrap);}
 const counts=data.metadata.scoped_table_rows;
 const labels=[['Events','events'],['Origins (all in scope)','origins'],['Unique peptide sequences','unique_peptide_sequences'],['Peptide units per sample','peptide_summary'],['pMHC candidates','pmhc_candidates'],['Candidate–Origin links','candidate_origin_links']];
 for(const [label,key] of labels){const card=el('div');card.className='card';card.append(el('strong',counts[key]),el('span',label));$('counts').append(card);}
 $('privacy').textContent=data.metadata.privacy_note; $('source-label').textContent=text(data.metadata.label)+(data.metadata.source_notices?.length?' · '+text(data.metadata.source_notices):'');
 $('scope').textContent=data.metadata.output_scope+' · Original source graph counts: '+JSON.stringify(data.metadata.original_project_graph_counts)+'. Displayed counts describe this scope, not a claim of complete sample processing.';
 function frequencies(rows,key){const m=new Map();for(const r of rows){const k=key(r);m.set(k,(m.get(k)||0)+1);}return [...m].map(([status,count])=>({status,count}));}
 table($('native-statuses'),['status','count'],frequencies(candidates,c=>text(c.html_native_prediction_status??c.prediction_status)));
 table($('prediction-statuses'),['status','count'],frequencies(predictions,p=>[p.source,p.prediction_status,p.record_kind].map(text).join(' / ')));
 let sort='candidate_id',ascending=true,page=0,current=null;const pageSize=50;
 const reviewLabel=id=>{const r=review.status(id);return NeoCandidateReview.labels[r.state]+(r.stale?' · 根拠更新・再確認が必要':'');};
 for(const v of [...new Set(candidates.map(c=>c.html_native_prediction_status??c.prediction_status).filter(v=>v!=null))].sort()){const o=el('option',v);o.value=v;$('status').append(o);}
 for(const v of [...new Set(candidates.map(c=>c.hla_class).filter(v=>v!=null))].sort()){const o=el('option',v);o.value=v;$('mhc').append(o);}
 function filtered(){const q=$('search').value.toLowerCase(),s=$('status').value,m=$('mhc').value;return candidates.filter(c=>(!$('review-filter').value||review.status(c.candidate_id).state===$('review-filter').value)&&(!s||(c.html_native_prediction_status??c.prediction_status)===s)&&(!m||c.hla_class===m)&&(!q||[c.candidate_id,c.peptide_sequence,c.mhc_key,c.native_grade,c.html_native_prediction_status??c.prediction_status,...predictions.filter(p=>p.candidate_id===c.candidate_id).map(p=>p.provider)].map(text).join(' ').toLowerCase().includes(q))).slice().sort((a,b)=>{let x=a[sort],y=b[sort],r;if(x==null||y==null)r=x==null?(y==null?0:1):-1;else r=typeof x==='number'&&typeof y==='number'?x-y:text(x).localeCompare(text(y));return (ascending?r:-r)||text(a.candidate_id).localeCompare(text(b.candidate_id));});}
 function phaseConditions(candidate) {
   const conditions = candidate.phase_conditions || [];
   return conditions.map(condition => condition.relation + ' (' +
     (condition.event_ids || []).join(', ') + ')').join('; ');
 }
 function render(){const all=filtered();page=Math.max(0,Math.min(page,Math.max(0,Math.ceil(all.length/pageSize)-1)));$('rows').replaceChildren();for(const c of all.slice(page*pageSize,(page+1)*pageSize)){const tr=el('tr');if(c.candidate_id===current)tr.className='selected';const td=el('td'),b=el('button',c.candidate_id);b.type='button';b.addEventListener('click',()=>show(c));td.append(b);tr.append(td);const ext=predictions.filter(p=>p.candidate_id===c.candidate_id&&p.source==='External');const oi=links.filter(l=>l.candidate_id===c.candidate_id);for(const v of [c.sample_id,c.peptide_sequence,c.mhc_key,c.native_grade??c.final_grade,c.native_rank,c.html_native_prediction_status??c.prediction_status,ext.length?ext.length+' records: '+[...new Set(ext.map(p=>text(p.provider)))].join(', '):'Not selected / no stored External record',c.peptide_phase_status,phaseConditions(c),oi.length,review.enabled?reviewLabel(c.candidate_id):'非公開モードのみ'])tr.append(el('td',v));$('rows').append(tr);}const start=all.length?page*pageSize+1:0,end=Math.min((page+1)*pageSize,all.length);$('range').textContent=`Showing ${start}–${end} of ${all.length} matching candidates (${candidates.length} in declared scope). Filters do not remove embedded records.`;$('previous').disabled=page===0;$('next').disabled=(page+1)*pageSize>=all.length;}
 function record(parent,label,value,kind){const d=el('details');d.className=kind||'record';d.open=true;d.append(el('summary',label),pre(value));parent.append(d);}
 function show(c){current=c.candidate_id;const area=$('detail-body');area.replaceChildren();area.append(el('h3',c.peptide_sequence+' · '+c.mhc_key),el('p','Candidate: '+c.candidate_id+' · Native status: '+text(c.html_native_prediction_status??c.prediction_status)+' · Native Grade: '+text(c.native_grade??c.final_grade)+' · Native rank: '+text(c.native_rank)+' ('+text(c.native_rank_status)+')'));
 if(review.enabled)renderReview(area,c);
 const ol=links.filter(l=>l.candidate_id===c.candidate_id);area.append(el('h3','All '+ol.length+' linked Origins'));const os=el('div');os.id='selected-origins';const refs=new Set();for(const link of ol){const o=byId.get(link.origin_id),oe=eventLinks.filter(l=>l.origin_id===link.origin_id);for(const l of oe)refs.add(l.event_ref);record(os,link.origin_id+' · transcript '+text(o?.transcript_id),{origin:o,candidate_origin_link:link,origin_event_links:oe},'origin-record');}area.append(os);area.append(el('h3','Associated Events (generation and contextual roles retained)'));const es=el('div');es.id='selected-events';for(const ref of refs)record(es,ref,byEvent.get(ref),'event-record');area.append(es);
 area.append(el('h3','Native and External prediction records — separate scales'));const ps=el('div');ps.id='selected-predictions';table(ps,['source','provider','predictor_version','model_version','analysis_id','run_id','task','metric','original_score_text','raw_score','unit','score_direction','prediction_status','record_kind','reason'],predictions.filter(p=>p.candidate_id===c.candidate_id));area.append(ps);const rs=el('div');table(rs,['analysis_id','evidence_id','original_score_text','raw_score','reference_percentile','status','reason','reference_id','reference_sha256','reference_count','method'],(t.external_reference_percentiles||[]).filter(r=>(r.candidate_ids||[]).includes(c.candidate_id)));area.append(el('h3','参照パーセンタイル（元スコアと別の派生値）'),rs);record(area,'All displayed Candidate annotations and existing reasons',c,'candidate-record');const expand=el('button','Expand all details for this candidate');expand.type='button';expand.addEventListener('click',()=>area.querySelectorAll('details').forEach(d=>{d.open=true;}));area.append(expand);render();$('detail-heading').focus();}
 $('search').addEventListener('input',()=>{page=0;render();});for(const id of ['status','mhc','review-filter'])$(id).addEventListener('change',()=>{page=0;render();});
 for(const b of document.querySelectorAll('[data-sort]'))b.addEventListener('click',()=>{if(sort===b.dataset.sort)ascending=!ascending;else{sort=b.dataset.sort;ascending=true;}for(const th of document.querySelectorAll('th[aria-sort]'))th.removeAttribute('aria-sort');b.closest('th').setAttribute('aria-sort',ascending?'ascending':'descending');render();});
 $('previous').addEventListener('click',()=>{page--;render();});$('next').addEventListener('click',()=>{page++;render();});$('metadata').textContent=JSON.stringify(data.metadata,null,2);
 for(const name of Object.keys(t)){const o=el('option',name+'.tsv ⇔ embedded table');o.value=name;$('table-choice').append(o);}
 $('table-choice').addEventListener('change',()=>{$('table-data').textContent=JSON.stringify(t[$('table-choice').value],null,2);});$('table-choice').dispatchEvent(new Event('change'));

 function downloadText(value,name,type){const a=el('a'),url=URL.createObjectURL(new Blob([value],{type}));a.href=url;a.download=name;a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);}
 function renderReview(area,c){
   const box=el('section');box.id='candidate-review';box.append(el('h3','人のレビュー: '+reviewLabel(c.candidate_id)));
   const old=review.latest(c.candidate_id),now=review.evidence.get(c.candidate_id),status=review.status(c.candidate_id);
   if(status.stale)box.append(el('p','根拠更新・再確認が必要。更新後の根拠を確認して明示的に再確認するまで、確認済み採用のTSVには含めません。'));
   const state=el('select');state.id='review-state';state.setAttribute('aria-label','人のレビュー状態');
   for(const value of NeoCandidateReview.states){const o=el('option',NeoCandidateReview.labels[value]);o.value=value;state.append(o);}state.value=old?.state||'unreviewed';
   const label=el('label','コメント（解析結果には反映しません）'),comment=el('textarea');comment.id='review-comment';comment.maxLength=100000;comment.value=old?.comment||'';label.append(comment);
   const save=el('button',status.stale?'更新後の根拠を確認し、明示的に再確認':'この根拠に対する判断を記録');save.type='button';save.id='review-record';
   save.addEventListener('click',()=>{review.record(c.candidate_id,state.value,comment.value);$('review-notice').textContent='判断を記録しました。レビューJSONを保存してください。';show(c);});
   box.append(state,label,save);record(box,'現在の根拠識別情報',{evidence_sha256:now.evidence_sha256,displayed_external_analysis_ids:now.displayed_external_analysis_ids});
   if(old && status.stale){record(box,'判断時の根拠（現在の値と比較してください）',JSON.parse(old.evidence_json));record(box,'現在の根拠',JSON.parse(now.evidence_json));}
   record(box,'この候補のレビュー履歴（UTC）',review.history.filter(h=>h.candidate_id===c.candidate_id).map(({evidence_json,...h})=>h));area.append(box);
 }
 if(review.enabled){
   $('review-controls').hidden=false;$('review-filter').disabled=false;$('review-filter').options[0].textContent='すべて';
   for(const value of NeoCandidateReview.states){const o=el('option',NeoCandidateReview.labels[value]);o.value=value;$('review-filter').append(o);}
   $('review-save').addEventListener('click',()=>downloadText(review.exportText(),'neoantimon2-review.json','application/json'));
   $('review-export').addEventListener('click',()=>downloadText(review.acceptedTsv(candidates),'neoantimon2-confirmed-accepted.tsv','text/tab-separated-values'));
   $('review-load').addEventListener('change',async()=>{const f=$('review-load').files[0];if(!f)return;try{const count=await review.loadText(await f.text());$('review-notice').textContent='レビューを再開しました。適用対象外の履歴 '+count+' 件は保持し、再保存します。';if(current)show(candidates.find(c=>c.candidate_id===current));else render();}catch(e){$('review-notice').textContent='読み込み拒否: '+e.message;}finally{$('review-load').value='';}});
 }

 $('download').addEventListener('click',()=>{const a=el('a'),url=URL.createObjectURL(new Blob([JSON.stringify(data,null,2)],{type:'application/json'}));a.href=url;a.download='neoantimon2-embedded-view.json';a.click();setTimeout(()=>URL.revokeObjectURL(url),1000);});render();
 if(!candidates.length)$('detail-body').textContent='No candidates in the declared scope. Inspect Event/Origin tables; this is not a negative prediction.';
})();
