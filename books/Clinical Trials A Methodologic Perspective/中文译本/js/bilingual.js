
(function(){
 function set(hide,save){
  document.body.classList.toggle('hide-src',!!hide);
  var b=document.getElementById('bi-toggle');
  if(b)b.textContent=hide?'显示英文原文':'隐藏英文原文';
  try{if(save)localStorage.setItem('pdf-bi-hide',hide?'1':'0');}catch(e){}
 }
 function init(){
  var b=document.getElementById('bi-toggle'); if(!b)return;
  var hide=false;
  try{hide=localStorage.getItem('pdf-bi-hide')==='1';}catch(e){}
  set(hide,false);
  b.addEventListener('click',function(){set(!document.body.classList.contains('hide-src'),true);});
 }
 if(document.readyState==='loading')document.addEventListener('DOMContentLoaded',init);else init();
})();
