<script setup lang="ts">
import DefaultTheme from 'vitepress/theme'
import { withBase } from 'vitepress'

const { Layout } = DefaultTheme
</script>

<template>
  <Layout>
    <template #home-hero-image>
      <div class="hero-video-frame">
        <video
          class="hero-video"
          :poster="withBase('/hero-poster.jpg')"
          autoplay
          loop
          muted
          playsinline
          preload="auto"
          aria-label="sci-form computational chemistry showcase video"
        >
          <source :src="withBase('/hero-video.mp4')" type="video/mp4" />
        </video>
      </div>
    </template>
  </Layout>
</template>
