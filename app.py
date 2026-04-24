"""
=============================================================================
1D ATIK ISI GERİ KAZANIM VE TERMO-EKONOMİK SİMÜLASYON
Demir-Çelik Endüstrisi - Tav Fırınları (EAO)
=============================================================================
Yönetici Denklemler:
  - İdeal gaz: ρ = P / (R·T)
  - Akışkan hızı: v = ṁ / (ρ·π·(D/2)²)
  - Reynolds: Re = ρ·v·D / μ
  - Darcy-Weisbach: ΔP = f·(L/D)·(ρ·v²/2), Blasius: f = 0.316/Re^0.25
  - İzolasyon iletim direnci: R_cond = ln((D+2t)/D) / (2·π·k·L)
  - Dış konveksiyon direnci: R_out = 1 / (h_eff·π·(D+2t)·L)
  - Isı kaybı: Q_loss = (T_ort - T_cevre) / R_toplam
  - Çıkış sıcaklığı: T_out = T_in - Q_loss / (ṁ·cp)
  - Net güç: Q_net = ṁ·cp·(T_out - 25°C) / 1000
=============================================================================
"""

import streamlit as st
import numpy as np
import plotly.graph_objects as go
import math

# ========================== SABİTLER ==========================
CP = 1005.0        # J/(kg·K) - Havanın özgül ısısı
R_AIR = 287.0      # J/(kg·K) - Hava gaz sabiti
MU = 4e-5          # Pa·s - Dinamik viskozite
P_ATM = 101325.0   # Pa - Atmosfer basıncı
K_INS = 0.06       # W/(m·K) - İzolasyon iletkenliği
H_EFF = 15.0       # W/(m²·K) - Dış etkin ısı transfer katsayısı
T_ENV_C = 25.0     # °C - Çevre sıcaklığı
T_ENV_K = T_ENV_C + 273.15  # K


# =================== TERMODİNAMİK HESAPLAMALAR ===================

def hesapla_yogunluk(T_K):
    """İdeal gaz denklemi ile yoğunluk hesabı. ρ = P/(R·T)"""
    return P_ATM / (R_AIR * T_K)


def hesapla_hiz(m_dot, rho, D):
    """Akışkan hızı: v = ṁ / (ρ·π·(D/2)²)"""
    A = math.pi * (D / 2.0) ** 2
    return m_dot / (rho * A)


def hesapla_reynolds(rho, v, D):
    """Reynolds sayısı: Re = ρ·v·D / μ"""
    return (rho * v * D) / MU


def hesapla_basinc_dusumu(Re, L, D, rho, v):
    """
    Darcy-Weisbach basınç düşümü.
    Türbülanslı akış (Re>4000): Blasius f = 0.316 / Re^0.25
    Laminer akış: f = 64 / Re
    """
    if Re > 4000:
        f = 0.316 / (Re ** 0.25)
    else:
        f = 64.0 / max(Re, 1.0)
    return f * (L / D) * (rho * v ** 2 / 2.0)


def hesapla_isil_direnc(D, t_ins, L):
    """
    Toplam ısıl direnç hesabı (K/W).
    R_cond = ln((D+2t)/D) / (2·π·k·L)
    R_out  = 1 / (h_eff·π·(D+2t)·L)
    """
    D_out = D + 2.0 * t_ins
    R_cond = math.log(D_out / D) / (2.0 * math.pi * K_INS * L)
    R_out = 1.0 / (H_EFF * math.pi * D_out * L)
    return R_cond + R_out, R_cond, R_out


def hesapla_sicaklik_profili(T_in_C, m_dot, L, D, t_ins, N=200):
    """
    Boru boyunca dx adımlarıyla sıcaklık düşüş profilini hesaplar.
    Her adımda yerel yoğunluk ve ısı kaybı yeniden hesaplanır.
    """
    dx = L / N
    T_curr_C = T_in_C
    x_arr = [0.0]
    T_arr = [T_in_C]

    for i in range(1, N + 1):
        T_curr_K = T_curr_C + 273.15
        # Yerel ısıl direnç (dx segmenti için)
        D_out = D + 2.0 * t_ins
        R_cond_dx = math.log(D_out / D) / (2.0 * math.pi * K_INS * dx)
        R_out_dx = 1.0 / (H_EFF * math.pi * D_out * dx)
        R_total_dx = R_cond_dx + R_out_dx

        # Segment ısı kaybı
        Q_loss_dx = (T_curr_K - T_ENV_K) / R_total_dx  # Watt
        dT = Q_loss_dx / (m_dot * CP)
        T_curr_C -= dT

        x_arr.append(i * dx)
        T_arr.append(T_curr_C)

    return np.array(x_arr), np.array(T_arr)


def hesapla_sistem(T_in_C, m_dot, L, D, t_ins):
    """Ana hesaplama fonksiyonu - tüm sonuçları döndürür."""
    # Ortalama sıcaklık tahmini (iteratif yaklaşım yerine profil kullan)
    x_prof, T_prof = hesapla_sicaklik_profili(T_in_C, m_dot, L, D, t_ins)
    T_out_C = T_prof[-1]
    T_avg_C = (T_in_C + T_out_C) / 2.0
    T_avg_K = T_avg_C + 273.15

    # Yoğunluk (ortalama sıcaklıkta)
    rho = hesapla_yogunluk(T_avg_K)

    # Hız
    v = hesapla_hiz(m_dot, rho, D)

    # Reynolds
    Re = hesapla_reynolds(rho, v, D)

    # Basınç düşümü
    dP = hesapla_basinc_dusumu(Re, L, D, rho, v)

    # Isıl direnç
    R_total, R_cond, R_out = hesapla_isil_direnc(D, t_ins, L)

    # Toplam ısı kaybı (global)
    Q_loss = (T_avg_K - T_ENV_K) / R_total  # W

    # Net kazanılan güç
    Q_net_kW = m_dot * CP * (T_out_C - T_ENV_C) / 1000.0

    return {
        "T_out_C": T_out_C,
        "T_avg_C": T_avg_C,
        "rho": rho,
        "v": v,
        "Re": Re,
        "dP": dP,
        "R_total": R_total,
        "R_cond": R_cond,
        "R_out": R_out,
        "Q_loss_W": Q_loss,
        "Q_loss_kW": Q_loss / 1000.0,
        "Q_net_kW": Q_net_kW,
        "x_prof": x_prof,
        "T_prof": T_prof,
    }


# =================== EKONOMİK ANALİZ ===================

def hesapla_ekonomi(Q_net_kW, elektrik_fiyat, dogalgaz_fiyat, yillik_saat=8000):
    """
    Termo-ekonomik analiz.
    %80 verimli doğalgaz kazanına kıyasla yıllık tasarruf.
    """
    if Q_net_kW <= 0:
        return {"yillik_enerji_kWh": 0, "tasarruf_dolar": 0, "kazan_maliyet": 0}

    yillik_enerji_kWh = Q_net_kW * yillik_saat
    # Doğalgaz kazanında aynı enerjiyi üretmek için gereken yakıt enerjisi
    kazan_yakit_kWh = yillik_enerji_kWh / 0.80  # %80 verim
    kazan_maliyet = kazan_yakit_kWh * dogalgaz_fiyat
    tasarruf_dolar = kazan_maliyet

    return {
        "yillik_enerji_kWh": yillik_enerji_kWh,
        "tasarruf_dolar": tasarruf_dolar,
        "kazan_maliyet": kazan_maliyet,
    }


# =================== STREAMLİT UI ===================

def build_ui():
    """Streamlit kullanıcı arayüzü."""
    st.set_page_config(
        page_title="EAO Atık Isı Geri Kazanım Simülasyonu",
        page_icon="🔥",
        layout="wide",
    )

    # ---- Özel CSS ----
    st.markdown("""
    <style>
    @import url('https://fonts.googleapis.com/css2?family=Inter:wght@400;600;700&display=swap');
    html, body, [class*="css"] { font-family: 'Inter', sans-serif; }
    .main-title {
        text-align: center; font-size: 2rem; font-weight: 700;
        background: linear-gradient(90deg, #ff6b35, #f7c948);
        -webkit-background-clip: text; -webkit-text-fill-color: transparent;
        margin-bottom: 0.2rem;
    }
    .sub-title {
        text-align: center; font-size: 1rem; color: #888;
        margin-bottom: 1.5rem;
    }
    div[data-testid="stMetric"] {
        background: linear-gradient(135deg, #1e293b 0%, #334155 100%);
        border: 1px solid #475569; border-radius: 12px;
        padding: 16px 20px; box-shadow: 0 4px 14px rgba(0,0,0,0.25);
    }
    div[data-testid="stMetric"] label { color: #94a3b8 !important; font-size: 0.85rem; }
    div[data-testid="stMetric"] [data-testid="stMetricValue"] {
        color: #f8fafc !important; font-size: 1.8rem; font-weight: 700;
    }
    .stSidebar > div:first-child {
        background: linear-gradient(180deg, #0f172a 0%, #1e293b 100%);
    }
    </style>
    """, unsafe_allow_html=True)

    # ---- Başlık ----
    st.markdown('<p class="main-title">🔥 EAO Atık Isı Geri Kazanım Simülasyonu</p>', unsafe_allow_html=True)
    st.markdown('<p class="sub-title">1D Termo-Ekonomik Analiz Paneli — Demir-Çelik Endüstrisi</p>', unsafe_allow_html=True)

    # ============ SIDEBAR GİRDİLER ============
    with st.sidebar:
        st.header("⚙️ Sistem Parametreleri")
        st.markdown("---")

        st.subheader("🌡️ Termal Parametreler")
        T_in_C = st.slider("Atık Gaz Giriş Sıcaklığı (°C)", 500, 1500, 850, step=10)
        m_dot = st.slider("Gaz Kütlesel Debisi (kg/s)", 0.5, 20.0, 5.0, step=0.5)

        st.subheader("📏 Geometrik Parametreler")
        L = st.slider("Boru Uzunluğu (m)", 10, 200, 80, step=5)
        D = st.slider("Boru İç Çapı (m)", 0.2, 2.0, 0.6, step=0.05)
        t_ins = st.slider("İzolasyon Kalınlığı (m)", 0.01, 0.20, 0.05, step=0.01)

        st.subheader("💰 Ekonomik Parametreler")
        elektrik_fiyat = st.number_input("Elektrik Birim Fiyatı ($/kWh)", 0.10, 0.50, 0.15, step=0.01, format="%.2f")
        dogalgaz_fiyat = st.number_input("Doğalgaz Birim Fiyatı ($/kWh)", 0.02, 0.10, 0.04, step=0.01, format="%.2f")

        st.markdown("---")
        st.caption("SI birim sistemi ile hesaplanır.")

    # ============ HESAPLAMALAR ============
    sonuc = hesapla_sistem(T_in_C, m_dot, float(L), D, t_ins)
    ekonomi = hesapla_ekonomi(sonuc["Q_net_kW"], elektrik_fiyat, dogalgaz_fiyat)

    # ============ METRİK KARTLARI ============
    col1, col2, col3, col4, col5 = st.columns(5)
    with col1:
        st.metric("🔋 Net Geri Kazanılan Güç", f"{sonuc['Q_net_kW']:.1f} kW")
    with col2:
        st.metric("🌡️ Çıkış Sıcaklığı", f"{sonuc['T_out_C']:.1f} °C")
    with col3:
        akis_rejimi = "Türbülanslı Akış" if sonuc["Re"] > 4000 else "Laminer Akış"
        st.metric("🌊 Reynolds Sayısı", f"{sonuc['Re']:,.0f}", delta=akis_rejimi, delta_color="off")
    with col4:
        st.metric("💨 Basınç Düşümü", f"{sonuc['dP']:.0f} Pa")
    with col5:
        st.metric("💵 Yıllık Tasarruf", f"${ekonomi['tasarruf_dolar']:,.0f}")

    # ============ UYARILAR ============
    if sonuc["dP"] > 5000:
        st.error("🚨 KRİTİK UYARI: Basınç Düşümü çok yüksek (>{:.0f} Pa), fan maliyetleri enerji kazancını geçebilir!".format(sonuc["dP"]))
    if sonuc["T_out_C"] < 200:
        st.warning("⚠️ YOĞUŞMA RİSKİ: Çıkış sıcaklığı {:.1f} °C < 200 °C — asit yoğuşması oluşabilir!".format(sonuc["T_out_C"]))

    st.markdown("---")

    # ============ GRAFİKLER ============
    graf_col, tablo_col = st.columns([3, 2])

    with graf_col:
        st.subheader("📈 Boru Boyunca Sıcaklık Profili")
        fig = go.Figure()
        fig.add_trace(go.Scatter(
            x=sonuc["x_prof"], y=sonuc["T_prof"],
            mode="lines", name="Sıcaklık",
            line=dict(color="#ff6b35", width=3),
            fill="tozeroy",
            fillcolor="rgba(255,107,53,0.15)",
        ))
        # Yoğuşma sınırı çizgisi
        fig.add_hline(y=200, line_dash="dash", line_color="#ef4444",
                      annotation_text="Yoğuşma Sınırı (200°C)",
                      annotation_position="top left")
        fig.update_layout(
            xaxis_title="Boru Uzunluğu (m)",
            yaxis_title="Sıcaklık (°C)",
            yaxis=dict(range=[0, T_in_C + 100]),
            template="plotly_dark",
            paper_bgcolor="rgba(0,0,0,0)",
            plot_bgcolor="rgba(15,23,42,0.8)",
            height=420,
            margin=dict(l=50, r=30, t=30, b=50),
            font=dict(family="Inter"),
        )
        st.plotly_chart(fig, use_container_width=True)

    with tablo_col:
        st.subheader("📊 Termo-Ekonomik Analiz")
        st.markdown(f"""
        | Parametre | Değer |
        |---|---|
        | **Yıllık Çalışma Süresi** | 8 000 saat |
        | **Geri Kazanılan Yıllık Enerji** | {ekonomi['yillik_enerji_kWh']:,.0f} kWh |
        | **Doğalgaz Kazan Verimi** | %80 |
        | **Eşdeğer Yakıt Maliyeti** | ${ekonomi['kazan_maliyet']:,.0f} |
        | **Yıllık Yakıt Tasarrufu** | **${ekonomi['tasarruf_dolar']:,.0f}** |
        """)

        st.markdown("---")
        st.subheader("🔬 Akış Detayları")
        akis_tipi = "Türbülanslı" if sonuc["Re"] > 4000 else "Laminer"
        st.markdown(f"""
        | Parametre | Değer |
        |---|---|
        | Ortalama Yoğunluk | {sonuc['rho']:.3f} kg/m³ |
        | Akışkan Hızı | {sonuc['v']:.2f} m/s |
        | Reynolds Sayısı | {sonuc['Re']:,.0f} |
        | Akış Rejimi | **{akis_tipi}** |
        | Isıl Kayıp | {sonuc['Q_loss_kW']:.1f} kW |
        | R_iletim | {sonuc['R_cond']:.5f} K/W |
        | R_dış | {sonuc['R_out']:.5f} K/W |
        """)


# =================== ANA GİRİŞ NOKTASI ===================
if __name__ == "__main__":
    build_ui()
