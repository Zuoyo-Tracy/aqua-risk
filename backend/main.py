"""
FastAPI 后端入口
杭嘉湖平原水产养殖灾害风险监测预警平台
"""

from fastapi import FastAPI
from fastapi.middleware.cors import CORSMiddleware

app = FastAPI(
    title="AquaRisk API",
    description="水产养殖灾害风险监测预警——实时计算引擎",
    version="0.1.0"
)

# CORS：允许前端跨域访问
app.add_middleware(
    CORSMiddleware,
    allow_origins=["*"],
    allow_methods=["*"],
    allow_headers=["*"],
)


@app.get("/health")
def health():
    return {"status": "ok"}


# ============================================================
# 后续模块逐步注册路由（第 3-6 周）
# ============================================================
# from compute.flood import router as flood_router
# app.include_router(flood_router)       # GET /api/flood
# app.include_router(typhoon_router)     # GET /api/typhoon
# app.include_router(water_router)       # GET /api/water
# app.include_router(disease_router)     # GET /api/disease
# app.include_router(composite_router)   # GET /api/composite
# from ai.chat import router as chat_router
# app.include_router(chat_router)        # POST /api/chat
